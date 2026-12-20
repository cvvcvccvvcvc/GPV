"""Run the OPV filtering transfer experiment from a verified prepared dataset."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import time

import duckdb

from analytics.io.artifacts import write_json_atomic
from analytics.io.duckdb import available_cpu_count, configure_duckdb_memory, set_duckdb_temp_directory
from .counts import GeneCounts
from .evaluation import evaluate
from .inputs import load_inputs, prepare_calls


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared-dataset", type=Path, required=True)
    parser.add_argument("--batch", action="append", required=True, help="Prepared batch ID; repeat for a larger cohort")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--retention-target", type=float, default=0.8)
    parser.add_argument("--limit-blocks", type=int, help="Smoke check only; restrict the number of genomic blocks")
    args = parser.parse_args()
    if args.limit_blocks is not None and args.limit_blocks < 1:
        parser.error("--limit-blocks must be positive")
    if not 0 < args.retention_target <= 1:
        parser.error("--retention-target must lie in (0, 1]")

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
    with duckdb.connect() as connection:
        threads = available_cpu_count()
        connection.execute(f"SET threads={threads}")
        connection.execute("SET preserve_insertion_order=false")
        set_duckdb_temp_directory(connection, output / "tmp" / "duckdb")
        memory = configure_duckdb_memory(connection, threads)
        print(f"DuckDB resources: {threads} CPUs, {memory['memory_limit']}", flush=True)
        for number, block in enumerate(blocks, 1):
            checkpoint = checkpoint_dir / f"{number:04d}.npz"
            block_started = time.monotonic()
            if checkpoint.exists():
                partial = GeneCounts.load(checkpoint)
                reused += 1
            else:
                prepare_calls(connection, block, inputs.strategies)
                partial = GeneCounts(strategy_count)
                partial.add_calls(connection, "study_calls")
                partial.save(checkpoint)
                processed += 1
            counts.merge(partial)
            print(f"Block {number}/{len(blocks)} ({block.name}), "
                  f"{len(partial.local)} genes, {time.monotonic() - block_started:.1f} s", flush=True)

    evaluated_at = time.monotonic()
    summary = evaluate(counts, inputs.gene_ids, args.retention_target, output / "tables")
    performance = {
        "wall_seconds_this_invocation": round(time.monotonic() - started, 3),
        "evaluation_seconds": round(time.monotonic() - evaluated_at, 3),
        "processed_blocks": processed, "reused_blocks": reused,
        "duckdb_threads": threads, "duckdb_memory": memory,
    }
    write_json_atomic(output / "tables" / "summary.json", summary)
    write_json_atomic(output / "performance.json", performance)
    write_json_atomic(manifest_path, {"identity": identity, "status": "complete", "summary": summary})
    print(f"Completed ({'smoke' if args.limit_blocks else 'full selected cohort'}): "
          f"{summary['candidate_alleles']:,} candidate SNVs; {summary['estimated_genes']} estimable genes; "
          f"{performance['wall_seconds_this_invocation']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
