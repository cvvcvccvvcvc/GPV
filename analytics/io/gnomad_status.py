"""Resolve gnomAD lookup outcomes inside their original source scope."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
from collections.abc import Sequence

from analytics.io.artifacts import path_metadata
from analytics.io.variant_source import sql_string
from genomics.variants import read_failed_regions


def bind_gnomad_status(source, failures: Path | Sequence[Path] | None):
    """Associate each annotation dataset with its own archived failure table."""
    if "row_gnomad_status" in source.columns:
        return source
    paths = () if failures is None else (failures,) if isinstance(failures, Path) else tuple(failures)
    if source.members:
        if paths and len(paths) != len(source.members):
            raise ValueError("gnomAD failure tables must correspond to the annotation sources in order")
        members = tuple(bind_gnomad_status(member, paths[index] if paths else None)
                        for index, member in enumerate(source.members))
        return replace(source, members=members, gnomad_failures=(),
                       columns=(*source.columns, "row_gnomad_status"),
                       identity={"gnomad_status_members": [member.identity for member in members]})
    regions = tuple((chrom, start, end) for chrom, (_, intervals) in read_failed_regions(paths, "gnomad").items()
                    for start, end in intervals)
    return replace(source, gnomad_failures=regions, columns=(*source.columns, "row_gnomad_status"),
                   identity={"source": source.identity, "gnomad_failures": [path_metadata(path) for path in paths]})


def annotated_status_sql(base_sql: str, columns: tuple[str, ...], regions: tuple) -> str:
    """Prefer observed outcomes, and consult historical failures only within this source."""
    explicit = "b.gnomad_lookup_status" if "gnomad_lookup_status" in columns else "''"
    af = "try_cast(nullif(b.gnomad_af, '') AS DOUBLE)" if "gnomad_af" in columns else "NULL::DOUBLE"
    consequence = "coalesce(b.gnomad_csq, '')" if "gnomad_csq" in columns else "''"
    normalization = "coalesce(b.lookup_status, '')" if "lookup_status" in columns else "''"
    raw_chrom = "regexp_replace(split_part(b.variant_key, ':', 1), '^chr', '')"
    chrom = f"CASE WHEN {raw_chrom}='M' THEN 'MT' ELSE {raw_chrom} END"
    position = "try_cast(split_part(b.variant_key, ':', 2) AS BIGINT)"
    failed = "false"
    if regions:
        values = ",".join(f"({sql_string(c)},{start},{end})" for c, start, end in regions)
        failed = (f"EXISTS (SELECT 1 FROM (VALUES {values}) f(chrom, start1, end1) "
                  f"WHERE f.chrom={chrom} AND {position} BETWEEN f.start1 AND f.end1)")
    return (f"(SELECT b.*, CASE WHEN {explicit}='found' OR isfinite({af}) OR {consequence}<>'' THEN 'found' "
            f"WHEN {explicit} IN ('not_found','lookup_failed') THEN {explicit} "
            f"WHEN {normalization} NOT IN ('','ok') OR {position} IS NULL OR {position} <= 0 THEN 'lookup_failed' "
            f"WHEN {failed} THEN 'lookup_failed' ELSE 'not_found' END AS row_gnomad_status FROM {base_sql} b)")


def collapsed_status_sql(column: str) -> str:
    """One successful absence resolves a failed lookup; any positive observation wins."""
    return (f"CASE WHEN bool_or({column}='found') THEN 'found' "
            f"WHEN bool_or({column}='not_found') THEN 'not_found' ELSE 'lookup_failed' END")
