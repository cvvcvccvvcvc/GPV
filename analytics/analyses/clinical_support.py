"""Exact allele–gene–strategy evidence for ClinVar filtering and the QC download."""

from pathlib import Path

import duckdb
import pandas as pd

from analytics.derivations.taxonomy import HUMAN_LINEAGE
from analytics.io.artifacts import write_text_atomic
from analytics.io.duckdb import available_cpu_count, configure_duckdb_memory
from analytics.io.variant_source import resolve_variant_table_source, variant_source_sql
from genomics.variants import parse_variant_key
from .basic_filtering import LONG_READ_STRATEGY, _resolve_filter_sources, _support_source_sql, candidate_position_sql
from .variant_summary_aggregation import _register_reference_tables


def clinical_support_rows(inputs, keys: pd.Series) -> pd.DataFrame:
    annotations, columns = _resolve_filter_sources(inputs.variant_annotation_sources, inputs.variant_strategy_support_tsvs)
    source = _support_source_sql(inputs.variant_strategy_support_tsvs, columns)
    if all(run.prepared_cache_dir is not None for run in inputs.source_runs):
        prepared = [run.prepared_cache_dir.parent / "filter_support" / "manifest.json" for run in inputs.source_runs]
        source = variant_source_sql(resolve_variant_table_source(prepared, required_columns=set(columns)))
    keys = keys.drop_duplicates().to_frame("variant_key")
    with duckdb.connect() as db:
        threads = available_cpu_count()
        db.execute(f"SET threads={threads}")
        configure_duckdb_memory(db, threads)
        db.register("clinical_keys", keys)
        _register_reference_tables(db, genes_path=inputs.genes_tsvs, target_features_path=inputs.target_features_tsvs,
                                   annotation_failures_path=inputs.annotation_failure_tsvs)
        pos = candidate_position_sql()
        rows = db.execute(f"""
            WITH called AS (SELECT s.* FROM {source} s SEMI JOIN clinical_keys USING (variant_key)),
            annotations AS (SELECT * FROM {variant_source_sql(annotations)} SEMI JOIN clinical_keys USING (variant_key))
            SELECT s.*, coalesce(c.target_context,'other') AS target_context,
                a.vep_status, a.vep_primary_consequence, a.vep_consequence_terms, a.vep_transcript_id, a.vep_mane_select
            FROM called s JOIN annotations a USING (variant_key, gene_id) JOIN gene_begins g ON g.gene_id=a.gene_id
            LEFT JOIN target_contexts c ON c.gene_id=a.gene_id AND ({pos}) >= c.start0 AND ({pos}) < c.end0
        """).fetchdf()
    if rows.duplicated(["variant_key", "gene_id", "strategy"]).any():
        raise ValueError("Repeated ClinVar allele/gene/strategy support contexts")
    for col in ("alt_support_ortholog_count", "alt_support_row_count", "human_lineage_depth", "snv_indel_clearance_bp",
                "nearest_indel_target_start0", "nearest_indel_target_end0", "nearest_indel_distance_bp"):
        rows[col] = pd.to_numeric(rows[col].replace("", None), errors="raise").astype("Int64")
    return rows


def write_pathogenic_csv(variants: pd.DataFrame, evidence: pd.DataFrame, output: Path) -> None:
    context = evidence.loc[evidence.variant_key.isin(variants.variant_key)].copy()
    if set(context.variant_key) != set(variants.variant_key):
        raise ValueError("Some pathogenic alleles have no matching strategy evidence for QC")
    coordinates = [parse_variant_key(key) for key in context.variant_key]
    for index, col in enumerate(("chrom", "pos", "ref", "alt")):
        context[col] = [coord[index] for coord in coordinates]
    context["supporting_clade"] = context.human_lineage_depth.map(dict(enumerate(name for _, name in HUMAN_LINEAGE)))
    context["in_union_strategy"] = context.strategy.ne(LONG_READ_STRATEGY)
    primary = context[context.in_union_strategy].groupby("variant_key")
    context["union_strategy_count"] = context.variant_key.map(primary.strategy.nunique()).fillna(0).astype(int)
    context["union_max_orthologs"] = context.variant_key.map(primary.alt_support_ortholog_count.max()).fillna(0).astype(int)
    context["in_union"] = context.union_strategy_count.gt(0)
    context["union_pass_3_2"] = context.union_strategy_count.ge(2) & context.union_max_orthologs.ge(3)
    present = context.nearest_indel_distance_bp.notna()
    context["nearest_indel_type"] = ""
    context.loc[present, "nearest_indel_type"] = "deletion"
    context.loc[present & context.nearest_indel_target_start0.eq(context.nearest_indel_target_end0), "nearest_indel_type"] = "insertion"
    extra = [c for c in variants if c != "variant_key" and c not in context]
    context = context.merge(variants[["variant_key", *extra]], on="variant_key", validate="many_to_one")
    context = context.sort_values(["variant_key", "gene_id", "strategy"])
    write_text_atomic(output, context.to_csv(index=False))
