"""Read the immutable, prepared candidate and exact-support tables."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from analytics.analyses.basic_filtering import LONG_READ_STRATEGY
from analytics.io.gnomad_status import bind_gnomad_status, collapsed_status_sql
from analytics.io.prepared_dataset import load_prepared_dataset
from analytics.io.run_inputs import SourceRun, _source_compatibility
from analytics.io.variant_source import (
    VariantTableSource,
    resolve_variant_table_source,
    sql_string,
    variant_source_blocks,
    variant_source_sql,
)


@dataclass(frozen=True)
class Block:
    name: str
    annotations: VariantTableSource
    support: VariantTableSource


@dataclass(frozen=True)
class StudyInputs:
    sources: tuple[SourceRun, ...]
    supplement_id: str | None
    strategies: tuple[str, ...]
    gene_ids: tuple[str, ...]
    blocks: tuple[Block, ...]


def load_inputs(dataset: Path, batch_ids: tuple[str, ...]) -> StudyInputs:
    sources, supplement = load_prepared_dataset(dataset, run_ids=batch_ids)
    strategies = tuple(s for s in sources[0].alignment_manifest["strategies"] if s != LONG_READ_STRATEGY)
    genes: set[str] = set()
    contract = _source_compatibility(sources[0])
    for source in sources:
        if _source_compatibility(source) != contract:
            raise ValueError(f"Incompatible prepared source: {source.run_dir}")
        primary = tuple(s for s in source.alignment_manifest["strategies"] if s != LONG_READ_STRATEGY)
        if primary != strategies:
            raise ValueError("Selected batches have differing primary alignment strategies")
        if genes.intersection(source.target_gene_ids):
            raise ValueError("Selected batches contain overlapping target Gene IDs")
        genes.update(source.target_gene_ids)
    if not strategies or not genes:
        raise ValueError("The study needs primary alignment strategies and target genes")

    annotations = resolve_variant_table_source(
        tuple(s.variant_annotations_source for s in sources),
        required_columns={"variant_key", "gene_id", "event_type", "lookup_status", "gnomad_af"},
    )
    annotations = bind_gnomad_status(annotations, tuple(s.annotation_failures_tsv for s in sources))
    support = resolve_variant_table_source(
        tuple(s.run_dir / "filter_support" / "manifest.json" for s in sources),
        required_columns={"variant_key", "gene_id", "strategy", "ortholog_support_profile"},
    )
    annotation_blocks = {b.identity["block"]: b for b in variant_source_blocks(annotations)}
    support_blocks = {b.identity["block"]: b for b in variant_source_blocks(support)}
    if support_blocks.keys() - annotation_blocks.keys():
        raise ValueError("Prepared support contains a block absent from annotations")
    blocks = tuple(
        Block(name, annotation_blocks[name], block)
        for name, block in sorted(support_blocks.items()) if block.row_count
    )
    if not blocks:
        raise ValueError("The prepared batches contain no variant-support blocks")
    return StudyInputs(sources, supplement, strategies, tuple(sorted(genes)), blocks)


def prepare_calls(connection, block: Block, strategies: tuple[str, ...]) -> None:
    """Create primary-Union SNV calls with the report's allele-level gnomAD status."""
    primary = ",".join(sql_string(strategy) for strategy in strategies)
    connection.execute(f"""
        CREATE OR REPLACE TEMP VIEW study_calls AS
        WITH annotations AS (
            SELECT variant_key, {collapsed_status_sql('row_gnomad_status')} AS gnomad_status
            FROM {variant_source_sql(block.annotations)}
            WHERE variant_key <> ''
            GROUP BY variant_key
            HAVING bool_or(lower(event_type) = 'snv')
        )
        SELECT s.variant_key, s.gene_id, s.strategy, a.gnomad_status,
               s.ortholog_support_profile
        FROM {variant_source_sql(block.support)} s
        JOIN annotations a USING (variant_key)
        WHERE s.strategy IN ({primary})
    """)
