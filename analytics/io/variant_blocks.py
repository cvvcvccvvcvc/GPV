"""Prepare compressed genomic blocks for allele-level analytics."""

from __future__ import annotations

import shutil
from pathlib import Path

import duckdb

from analytics.io.artifacts import write_json_atomic
from analytics.io.duckdb import available_cpu_count, configure_duckdb_memory, set_duckdb_temp_directory
from analytics.io.variant_source import (
    PREPARED_VARIANT_SCHEMA,
    VariantTableSource,
    resolve_variant_table_source,
    sql_string,
    variant_source_sql,
)

BLOCK_BASES = 10_000_000


def prepare_parquet_dataset(variants: VariantTableSource, destination: Path, source_id: str) -> None:
    """Repartition typed-as-text input once, preserving every value and duplicate."""
    manifest_path = destination / "manifest.json"
    if manifest_path.is_file():
        cached = resolve_variant_table_source(manifest_path, required_columns={"variant_key"})
        if cached.identity.get("source_id") == source_id:
            return
        raise ValueError(f"Prepared variant source identity mismatch: {destination}")
    if destination.exists():
        if destination.is_symlink():
            raise ValueError(f"Unsafe variant preparation path: {destination}")
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    with duckdb.connect() as connection:
        cpus = available_cpu_count()
        connection.execute(f"SET threads={cpus}")
        configure_duckdb_memory(connection, cpus)
        connection.execute("SET preserve_insertion_order=false")
        set_duckdb_temp_directory(connection, destination / '.tmp')
        connection.execute(
            f"COPY (SELECT *, CASE WHEN regexp_full_match(split_part(variant_key, ':', 1), '[A-Za-z0-9]+') "
            "AND try_cast(split_part(variant_key, ':', 2) AS BIGINT)>0 THEN "
            "split_part(variant_key, ':', 1)||'_'||cast(floor((cast(split_part(variant_key, ':', 2) AS BIGINT)-1)/"
            f"{BLOCK_BASES}) AS BIGINT) ELSE 'invalid' END AS report_block FROM {variant_source_sql(variants)}) "
            f"TO {sql_string(destination)} (FORMAT PARQUET, COMPRESSION ZSTD, PARTITION_BY (report_block), "
            "ROW_GROUP_SIZE 100000)"
        )
        partitions = []
        for path in sorted(destination.glob("report_block=*/*.parquet")):
            rows = connection.execute(f"SELECT count(*) FROM read_parquet({sql_string(path)}, hive_partitioning=false)").fetchone()[0]
            partitions.append({
                "partition_id": path.parent.name.removeprefix("report_block="),
                "path": str(path.relative_to(destination)), "row_count": rows,
                "size_bytes": path.stat().st_size,
            })
        if not partitions:
            empty_path = destination / "empty.parquet"
            connection.execute(
                f"COPY (SELECT * FROM {variant_source_sql(variants)} WHERE false) "
                f"TO {sql_string(empty_path)} (FORMAT PARQUET, COMPRESSION ZSTD)"
            )
            partitions.append({"partition_id": "invalid", "path": empty_path.name,
                               "row_count": 0, "size_bytes": empty_path.stat().st_size})
    row_count = sum(x["row_count"] for x in partitions)
    if variants.row_count is not None and row_count != variants.row_count:
        raise ValueError("Prepared variant row count differs from source evidence")
    write_json_atomic(destination / "manifest.json", {
        "schema": PREPARED_VARIANT_SCHEMA, "status": "complete", "format": "parquet",
        "source_id": source_id, "fields": list(variants.columns),
        "row_count": row_count, "partitions": partitions,
    })
