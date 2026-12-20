"""Run the OPV filtering transfer experiment from a verified prepared dataset."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack
import multiprocessing
import os
import shutil
from tempfile import TemporaryDirectory
import json
from pathlib import Path
import subprocess
import time

import duckdb

from analytics.io.artifacts import write_json_atomic
from analytics.io.duckdb import (
    LOCAL_SCRATCH_ENV, available_cpu_count, configure_duckdb_memory, _memory_limit_setting, _parse_memory_setting,
)
from .counts import GeneCounts, process_block
from .evaluation import evaluate
from .inputs import load_inputs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared-dataset", type=Path, required=True)
    parser.add_argument("--batch", action="append", required=True, help="Prepared batch ID; repeat for a larger cohort")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--retention-target", type=float, default=0.8)
    parser.add_argument("--limit-blocks", type=int, help="Smoke check only; restrict the number of genomic blocks")
    parser.add_argument("--workers", type=int, default=1, help="Independent genomic-block workers")
    parser.add_argument("--local-scratch", type=Path, help="Node-local base directory for temporary DuckDB files")
    parser.add_argument("--duckdb-temp-limit-gb", type=int, help="DuckDB spill limit in GiB per worker")
    args = parser.parse_args()
    if not 1 <= args.workers <= available_cpu_count():
        parser.error("--workers must fit within the allocated CPU count")
    if args.limit_blocks is not None and args.limit_blocks < 1:
        parser.error("--limit-blocks must be positive")
    if not 0 < args.retention_target <= 1:
        parser.error("--retention-target must lie in (0, 1]")
    if args.duckdb_temp_limit_gb is not None and args.duckdb_temp_limit_gb < 1:
        parser.error("--duckdb-temp-limit-gb must be positive")
    if args.duckdb_temp_limit_gb is not None:
        os.environ["GAPH_DUCKDB_TEMP_LIMIT"] = f"{args.duckdb_temp_limit_gb}GiB"
    with ExitStack() as stack:
        if args.local_scratch is not None:
            scratch = args.local_scratch.resolve(strict=True)
            free = shutil.disk_usage(scratch).free
            if args.duckdb_temp_limit_gb is not None:
                required = args.workers * args.duckdb_temp_limit_gb * 1024**3
                if free < required:
                    raise ValueError(f"Insufficient local scratch: {free / 1024**3:.1f} GiB free, "
                                     f"{required / 1024**3:.1f} GiB of configured spill limits")
            private = stack.enter_context(TemporaryDirectory(prefix="gaph-pareto-", dir=scratch))
            os.environ[LOCAL_SCRATCH_ENV] = private
            stack.callback(os.environ.pop, LOCAL_SCRATCH_ENV, None)
            print(f"Node-local DuckDB scratch: {private} ({free / 1024**3:.1f} GiB free)", flush=True)
        run(args)


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    inputs = load_inputs(args.prepared_dataset, tuple(args.batch))
    blocks = inputs.blocks[:args.limit_blocks]
    output = args.outdir.resolve()
    dataset = args.prepared_dataset.resolve()
    if output == dataset or dataset in output.parents or output in dataset.parents:
        raise ValueError("Output must be outside the immutable prepared dataset")
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    identity = {
        "schema": "gaph_pareto_gene_transfer_v1", "git_commit": revision,
        "prepared_dataset": str(dataset), "batches": args.batch,
        "source_ids": [source.source_id for source in inputs.sources],
        "gnomad_supplement": inputs.supplement_id, "primary_strategies": list(inputs.strategies),
        "gene_count": len(inputs.gene_ids), "block_names": [block.name for block in blocks],
        "smoke_only": args.limit_blocks is not None, "retention_target": args.retention_target,
    }
    output.mkdir(parents=True, exist_ok=True)
    manifest_path = output / "manifest.json"
    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text())
        if previous["identity"] != identity:
            raise ValueError(f"Output belongs to a different study: {output}")
    checkpoint_dir = output / "derived" / "blocks"
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    write_json_atomic(manifest_path, {"identity": identity, "status": "running"})
    print(f"Loaded {len(inputs.gene_ids)} target genes, {len(blocks)} blocks, "
          f"{len(inputs.strategies)} primary strategies", flush=True)
    print(f"Input verification elapsed: {time.monotonic() - started:.1f} s", flush=True)

    strategy_count = len(inputs.strategies)
    counts = GeneCounts(strategy_count)
    processed, reused = 0, 0
    total_cpus = available_cpu_count()
    threads = max(1, total_cpus // args.workers)
    with duckdb.connect() as connection:
        memory = configure_duckdb_memory(connection, total_cpus)
    per_worker_memory = _memory_limit_setting(_parse_memory_setting(memory["memory_limit"]) / args.workers)
    print(f"DuckDB resources: {args.workers} block workers, {threads} CPUs and "
          f"{per_worker_memory} per worker", flush=True)
    pending = []
    for number, block in enumerate(blocks, 1):
        checkpoint = checkpoint_dir / f"{number:04d}.npz"
        if checkpoint.exists():
            counts.merge(GeneCounts.load(checkpoint))
            reused += 1
        else:
            pending.append((number, block, checkpoint))
    if reused:
        print(f"Reused {reused}/{len(blocks)} completed blocks", flush=True)
    if pending:
        with ProcessPoolExecutor(max_workers=args.workers,
                                 mp_context=multiprocessing.get_context("spawn")) as executor:
            futures = {
                executor.submit(process_block, block, inputs.strategies, checkpoint, threads,
                                per_worker_memory, output / "tmp" / f"duckdb-{number:04d}"):
                                (number, block.name, checkpoint)
                for number, block, checkpoint in pending
            }
            for future in as_completed(futures):
                number, name, checkpoint = futures[future]
                gene_count, elapsed = future.result()
                counts.merge(GeneCounts.load(checkpoint))
                processed += 1
                print(f"Completed {processed + reused}/{len(blocks)}, block {number} ({name}), "
                      f"{gene_count} genes, {elapsed:.1f} s", flush=True)

    evaluated_at = time.monotonic()
    summary = evaluate(counts, inputs.gene_ids, args.retention_target, output / "tables")
    performance = {
        "wall_seconds_this_invocation": round(time.monotonic() - started, 3),
        "evaluation_seconds": round(time.monotonic() - evaluated_at, 3),
        "processed_blocks": processed, "reused_blocks": reused,
        "block_workers": args.workers, "duckdb_threads_per_worker": threads,
        "duckdb_memory_per_worker": per_worker_memory, "duckdb_memory": memory,
        "duckdb_local_scratch": args.local_scratch is not None,
        "duckdb_temp_limit_gb_per_worker": args.duckdb_temp_limit_gb,
    }
    write_json_atomic(output / "tables" / "summary.json", summary)
    write_json_atomic(output / "performance.json", performance)
    write_json_atomic(manifest_path, {"identity": identity, "status": "complete", "summary": summary})
    print(f"Completed ({'smoke' if args.limit_blocks else 'full selected cohort'}): "
          f"{summary['candidate_alleles']:,} candidate SNVs; {summary['estimated_genes']} estimable genes; "
          f"{performance['wall_seconds_this_invocation']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
