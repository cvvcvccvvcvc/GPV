"""Pack only the eligible ClinVar background and its observed support for offline queries."""

import base64
import gzip
import math
import json

import pandas as pd

from analytics.analyses.basic_filtering import LONG_READ_STRATEGY
from analytics.vep.consequences import validation_consequence_membership_mask


def union_filter_data(cohort, evidence, eligible_genes, observed_keys):
    primary = evidence[evidence.strategy.ne(LONG_READ_STRATEGY)].copy()
    primary["effect_mask"] = [
        validation_consequence_membership_mask(terms) if status == "ok" else 0
        for terms, status in zip(primary.vep_consequence_terms, primary.vep_status)
    ]
    support_counts = primary.groupby("variant_key").strategy.nunique()
    scored = primary.groupby(["variant_key", "target_context", "effect_mask"], as_index=False).agg(
        orthologs=("alt_support_ortholog_count", "max"), depth=("human_lineage_depth", "max"),
        radius=("snv_indel_clearance_bp", "max"))
    evidence_by_key = {}
    for r in scored.itertuples(index=False):
        evidence_by_key.setdefault(r.variant_key, []).append([
            r.target_context, int(r.effect_mask), int(r.orthologs), int(r.depth),
            0 if pd.isna(r.radius) else int(r.radius)])
    rows = []
    for r in cohort.itertuples(index=False):
        if not eligible_genes.intersection(r.gene_ids.split("|")):
            continue
        observed = r.variant_key in observed_keys
        if observed and r.variant_key not in evidence_by_key:
            raise ValueError(f"Missing support for known Union observation {r.variant_key}")
        rows.append([r.variant_subtype,
                     r.target_context, int(r.consequence_mask), int(r.label_class == "benign"),
                     float(r.phyloP100way) if pd.notna(r.phyloP100way) and math.isfinite(r.phyloP100way) else None,
                     int(support_counts[r.variant_key]) if observed else 0,
                     evidence_by_key[r.variant_key] if observed else []])
    raw = json.dumps(rows, separators=(",", ":"), allow_nan=False).encode()
    return base64.b64encode(gzip.compress(raw, compresslevel=5, mtime=0)).decode()
