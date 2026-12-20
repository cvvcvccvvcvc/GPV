# Analytics Contract

Archived gnomAD lookup gaps can be supplemented by an explicit
`--gnomad-reannotation` snapshot. Version selection, source binding, cache
isolation, and coverage semantics are owned by
[the reannotation contract](../reannotation/README.md). Analytics remains a
read-only consumer and never acquires provider data to fill those gaps.

Read this document when changing analytics input compatibility, cache identity,
scientific derivations, or report interpretation. Use
`report_generation.md` only for the operator launch procedure.

## Ownership And Input Boundary

`analytics/` is a read-only consumer of one or more completed GAPH runs. It
does not repair pipeline evidence, fetch missing pipeline-owned annotations, or
write below a source run.

Each source run must contain:

- canonical Stage 1 target, selected-ortholog, feature, and taxonomy evidence;
- partitioned Stage 2 summaries, segments, compact events, and exact support;
- the Stage 3 partitioned ClinVar/gnomAD/VEP variant dataset and
  event-to-variant map;
- a complete root run manifest and its bound evidence inventory.

Multi-run analyses require the same current pipeline contracts, target and
reference identities, alignment strategy configuration, ClinVar and gnomAD
contracts, VEP backend/release, and variant columns. Accepted Gene IDs must be
disjoint. Missing evidence, incompatible runs, overlap, obsolete schemas, or an
incomplete shard set fail explicitly.

Alignment manifest Gene IDs must exactly match the query genes represented in
`fetch/orthologs.selected.tsv.gz`, all of which must belong to the fetched target
genes. A fetched target without selected orthologs remains in the target cohort
but has no alignment result. Combined alignment counts use the aligned gene
union, not the fetched target count.

There is no fallback to old pipeline aggregates, a synthetic cohort, or a
separate bulk-VEP artifact.

## Immutability And Verification

A completed source run is immutable. Before using a source cache, analytics:

1. validates the root manifest and its binding to `evidence_inventory.json`;
2. verifies every inventoried evidence file by content;
3. records a verification marker only under the external analytics root.

Later runs may reuse that marker while the exact file set and filesystem
metadata remain unchanged. A metadata change triggers full verification; a
content or membership mismatch fails.

Large variant shards stay in source runs and are queried as one virtual table.
Analytics materializes only reusable derivations and genuine run-set results.
It does not concatenate source evidence, create target-FASTA symlink trees, or
modify source metadata.

An optional Google Drive archive provider restores and verifies one complete
source at a time. Its prepared-source receipt binds the original root manifest
and evidence identity to hashed analytics outputs. Prepared sources retain the
same `source-id`; archive location, transport, and cache retention do not alter
scientific identity. This is a derived analytics input, not a synthetic pipeline
run or an alternative pipeline evidence schema.

Archived source packs expose variant annotations and exact strategy support as
compressed Parquet blocks. The report reads the same support fields for Basic
Filtering, the pathogenic summary, and clinical QC. Local runs provide support
through the same table interface using the annotation-support TSV.

A permanent prepared dataset publishes those existing packs with a cohort
manifest that binds archive tree hashes, prepared receipts, producer revision,
and the materialized gnomAD snapshot. Loading it uses the same prepared-source
validation and `SourceRun` interface as cache hits from archived inputs. It
does not require the archive transport or reapply the supplement. Its lifetime
is independent of the report's calculation identity and cache policy. See
[Permanent prepared datasets](report_generation.md#permanent-prepared-datasets)
for the publication and report commands.

Only the archive provider's own restored directories can be removed during
preparation. Local `--run-dir` trees remain read-only. `keep` retains reusable
prepared data and calculations. `discard` places new reusable data in a
separate work namespace, retains it on failure for resume, and removes it after
success. Existing persistent caches are not removed by this policy.

Candidate conservation operates on prepared genomic blocks with all contexts
of an allele together. Score frequencies are merged globally before exact
linear quantiles, Freedman-Diaconis histogram edges, and box summaries are
calculated. Medians and quantiles are not averaged across source runs or blocks.
Variant summaries merge allele-disjoint blocks with exact allele memberships
and AF frequencies. In discard mode, filtering consumes block-local relations
and retains only context/consequence histograms, not the full filter-score store.
Ordinary ClinVar validation stores only universe allele memberships; enabling
the target-space null still requires the full observed-variant store.

## Workspace And Identity

Every command requires an external `--analytics-root`:

```text
<analytics-root>/
  .strategy_report.lock
  cache/<source-id>/
    evidence_inventory.verified.json
    calculations/<calculation-id>/
      alignment_aggregates/
      annotation_support/
      taxonomy_summary/
  cache/calculations/<calculation-id>/clinvar_conditions/
  cache/reference_identity/
  analyses/<analysis-id>/
    manifest.json
    derived/
    reports/
    performance/
  slurm/
```

- `source-id` depends only on completed pipeline provenance.
- `calculation-id` depends on explicit algorithm/cache versions and the
  Python, R, and computation-library versions actually loaded.
- `analysis-id` depends on the unordered source-ID set, scientific options,
  and calculation identity.
- A report name selects an HTML file within one analysis; it does not create a
  second scientific cache.

Every scientific calculation change must bump its owning cache version, or the
top-level analytics semantics version when no narrower owner exists.
Documentation and HTML-only changes do not require a scientific cache bump.

One process owns an analytics root at a time. A concurrent writer exits rather
than racing shared caches. The lock file is only a rendezvous point; process
exit releases ownership even if the file remains.

A local phyloP BigWig is identified by streamed SHA-256 content. Its cached
filesystem identity avoids repeated hashing while the file is unchanged.
Moving identical content preserves analysis identity; replacing it invalidates
affected artifacts.

## Reusable Derivations

Analytics derives and fingerprints:

- strategy summary and feature coverage from Stage 2 summaries and segments;
- taxonomy summary from selected orthologs and canonical Stage 1 taxonomy;
- exact variant-strategy support and deepest supporting human-lineage clade
  from Stage 2 ortholog identities plus Stage 3 normalized event lineage;
- `analyses/<analysis-id>/derived/pathogenic_clinvar_hits.tsv.gz`, the complete
  pathogenic/likely-pathogenic allele detail and support table;
- run-set scientific tables used by report sections.

Completed continuous Firth result and distribution tables are cached by their
exact cohort, observed memberships, eligible genes, strategy order, model
definition, and calculation runtime. Rebuilding presentation or retrying a
later failed report stage therefore does not fit identical models again.

Annotation-support preparation is partition-local. Each worker reads only the
variant shards for its evidence partition, uses one DuckDB thread, and
atomically checkpoints its small derived tables. An identical rerun reuses
complete checkpoints and rebuilds missing ones. Partial checkpoint directories
are invalid and completed checkpoints are removed after the final per-source
cache is assembled.

Pipeline manifests may expose integrity counts, but analytics derives scientific
counts from row-level evidence. Report-specific thresholds, bins, taxonomic
scopes, ranks, and plotting tables never become pipeline source data.

## External Evidence Semantics

ClinVar and gnomAD record fields are allele-level. Repeated gene-context rows
are reconciled by canonical `variant_key`: a successful non-empty value is
shared, while conflicting non-empty values or a non-numeric gnomAD allele
frequency fail. The pipeline publishes AF with six significant digits;
supplements retain full precision. One precise AF and its exact six-digit
round-trip are compatible, and reconciliation retains that precise value.
Distinct precise values still conflict even if they round alike; there is no
arbitrary tolerance or choice between them. This reconciliation reads existing
prepared packs unchanged. VEP consequences and target context remain gene-context
evidence. The original lookup outcome is retained for source diagnostics.

Every annotation source resolves its own historical gnomAD failure intervals
before it is combined with other sources. All consumers use the same outcome,
including explicit found or absent observations from a supplement. A recorded
gnomAD consequence establishes presence even when numeric AF is missing. At allele
level a positive observation takes precedence, then a successful absence, then
an unresolved lookup. Invalid normalized keys and genuine unresolved outcomes
remain unavailable for the gnomAD denominator. QC counts these as unique
candidate alleles, while source and conservation diagnostics may count contexts.
All scientific gnomAD overlap plots, including target-context and consequence
stratification, use the resolved allele-level outcome.

The indexed ClinVar VCF used for validation must match the portable content
identity recorded by every source run. It may be located at a different path
from the pipeline launch.

Rows with non-`ok` pipeline VEP status remain explicit and appear as
`Not annotated` where a complete denominator is required. The optional
target-space null may issue new VEP and gnomAD requests for generated controls;
it uses the pipeline-pinned VEP release, and its backend/release are part of the
cache identity. Local VEP is probed before an analysis workspace is created.

## Report Semantics

Ortholog support and taxonomy feed support filters and QC. The retired
Ortholog Evidence heatmap/histogram preparation, family-support counts, and
site-aligned depth products are no longer calculated or stored. P/LP support
views retain exact supporting-ortholog counts, without those obsolete fields.

gnomAD Stratification is opt-in via `--gnomad-stratification`. When disabled,
its tab shows the enable option without building plots, as Matched Control does.
The flag controls presentation only: shared variant summaries and phyloP
calculations remain available to ClinVar Association and QC, and scientific
cache identity is unchanged.

### Strategy Concordance

Candidate Profile retains the pairwise Jaccard matrix and adds one interactive
area-proportional two-set diagram. A selection compares two strategies or one
strategy with the union of all other strategies. The matrix can select a pair.
Both views count distinct normalized alleles across gene contexts and include
all candidate variant types. “Only” refers to the selected pair, not necessarily
to all strategies. Directional coverage is shared / opposite-set size; an empty
denominator is undefined and displayed as `n/a`.

The diagram reuses summary counts: for strategy A, its intersection with the
other-strategy union is |A| minus its exclusive count, and that union's size is
the complete union minus A's exclusive count. Pairwise unions must never be
summed to derive the other-strategy union. No new evidence scan or scientific
cache version is required for this presentation.

### ClinVar Association

The static report reveals results after Calculate. The four support thresholds
apply only to the filtered Union. Both Union rows exclude the long-pseudoread
map-ont strategy and use the same union of eligible target genes. Type, canonical
target context and VEP consequence define the clinical background before testing
retrieval. Any active rule uses the matching candidate context and consequence before
applying the same gene-scoped thresholds as Basic Filtering. Zero thresholds recover the unfiltered Union.
Every eligible B/LB or P/LP allele remains in the denominator after selection.
ClinVar cache reads preserve Gene IDs as text, whether an allele has one gene
or several. The report validates the Union filter payload before computing the
genome-wide Basic Filtering grid.

Precision, B/LB recall, P/LP retrieval and F1 use observed counts within the
selected model cohort. The displayed BH family consists of estimable comparisons
for the selected query; an identical filtered Union reuses its baseline result.
A revised selection after first inspection is exploratory. The browser worker
uses two-sided Fisher, fixed-band CMH or Firth logistic regression with a
three-degree-of-freedom natural spline and profile-likelihood intervals. It
aggregates identical score and observation rows before fitting the model.

### Firth Model Diagnostics

Each continuous model retains its R warnings in the result reason. Models with
nonconvergence warnings or invalid effects, confidence limits, or p-values are
`not_estimable`; their inferential values are missing and do not enter BH
correction. Other warnings remain visible as `estimated_warning` alongside the
usable estimate. Missing or duplicate model results are an error rather than
silently leaving a pending result.

Association tables preserve log probabilities through Benjamini–Hochberg correction
within each selector family. The displayed scientific notation uses these logarithms
even below floating-point range. Fisher retains its two-sided probability ordering,
CMH uses the one-degree-of-freedom survival tail, and Firth uses the penalized
likelihood-ratio test for the ALT-observation coefficient.

### Pathogenic ClinVar Hits

Pathogenic and likely-pathogenic subtypes remain distinct in detail tables but
are combined in plots. Pathogenic ClinVar Hits and QC use the same exact
allele–gene–strategy profiles and four-filter rule as Basic Filtering and
ClinVar Association. The Union excludes minimap2 map-ont. Compare all
strategies applies clade, SNV indel radius, and ortholog thresholds separately
to each strategy, with the strategy minimum disabled. All thresholds start at
zero. The same eligible gene and strategy rows determine the allele, consequence,
support and condition plots. The condition background is fixed for the chosen
strategy or primary Union. These are exploratory stability filters.

The compact P/LP payload retains allele–gene consequence rows with their own
strategy memberships and allele–condition memberships. Client-side filtering
updates counts, consequences, support and conditions together, without reading
candidate archives. Consequences count allele–gene observations, including in
Union; other counts use distinct alleles. The summary cache version changes
when this retained relation changes; incompatible cached summaries are rebuilt.

QC owns the paginated `Variant details` table. Its allele selection is shared
with this tab, with a visible filter description, reset and return link. The
table's allele annotations and aggregate support fields refer to the original
observations. The complete TSV and `pathogenic_clinvar_support.csv` always
contain the unfiltered P/LP set including long-read-only alleles. The separate
selected CSV download contains only passing allele–gene–strategy rows and
records the selected thresholds and view in the filename. Both evidence exports
retain the original support values. The complete CSV includes the raw
support counts, resolved allele-level gnomAD status and the ortholog profile
used by Basic Filtering. The nearest
raw indel across SNV supporters includes
its ortholog and zero-based half-open target interval (an insertion is a boundary).
This uncapped minimum distance and the maximum passing radius across supporters
describe different observations. Empty indel coordinates mean unavailable or
inapplicable. Alleles without
named conditions remain in denominators; an empty selection has undefined
fractions, not zero fractions.

Exact-support distributions count one SNV per strategy. When an allele has
several target-gene contexts, the row with maximum ALT-supporting ortholog count
is selected and Gene ID breaks ties. Violin densities use log10 counts while
axes and individual-point hover show original counts; sparse distributions use
points and a box.
To keep large cohorts legible, individual points are shown only for groups of at
most 250 observations; the violin, box, mean line, and group size still reflect
every observation.
phyloP availability does not restrict this tab.

Conditions compare unique pathogenic/likely-pathogenic alleles with either
ClinVar alleles in eligible target genes or the complete pinned GRCh38 VCF.
Union uses the union of the original eligible genes; support filters never
shrink this background to the genes of retained hits.
Both arms use the selected variant type. Denominators include alleles without a
named condition, and one allele may contribute several conditions, so displayed
fractions need not sum to one. Disease identity prefers MedGen, then MONDO, then
OMIM; names are used only when identifiers are absent.
The paired condition chart can order its displayed conditions by the GAPH
fraction, the selected ClinVar-background fraction, or the absolute difference
between them.

The whole-VCF background is streamed locally and cached per calculation
identity. It counts distinct VCF alleles, merges repeated records, and excludes
mixed benign/likely-benign and pathogenic/likely-pathogenic classifications.
It describes variants and associated conditions in the VCF, not all clinical
assertion records.

### Basic Filtering

Variant type, target context, candidate VEP consequence, filter, and strategy
selection apply to both retention and gnomAD. Basic Filtering is descriptive:
it does not calculate ClinVar associations, odds ratios, or threshold p-values.

`Compare all strategies` uses each strategy's own candidate denominator.
`Union (excluding minimap2 map-ont)` excludes
`minimap2_map_ont_pseudoreads_30000_15000` before constructing either the allele
universe or strategy-support counts. Long-read-only alleles are absent; their
support cannot pass a union threshold. Other calling strategies/contexts use
any-member semantics and each normalized allele counts once. Individual and
Compare all strategies views retain all strategies. ClinVar Association uses the same primary Union.

Context is assigned from canonical target features at the first affected
normalized allele position, using the same context priority as the variant
summary. Consequence uses all `vep_consequence_terms` of a successful candidate
VEP annotation, not ClinVar molecular-consequence terms. Memberships can
overlap: synonymous includes `synonymous_variant` and `stop_retained_variant`
and does not exclude splice-region or other transcript effects. Failed or empty
VEP annotations remain in `All consequences` and `Not annotated`.
Both context and consequence must match the same gene-context row before its
support is eligible. Only then are support scores reduced per allele/strategy
and union, preventing support from another gene or consequence from passing a
selected threshold. The standalone strategy support curve counts calls within
the same eligible gene context.

Filters include minimum exact-ALT ortholog support, minimum strategy support,
human-lineage taxonomy, and SNV indel exclusion. Numeric support takes the maximum
within eligible allele/strategy contexts, never a sum across strategies.
Taxonomy retains an allele if at least one exact supporting ortholog belongs to
the selected clade, for both SNVs and indels. It uses the same normalized
allele–gene–strategy relation as the numeric filters. It does not realign
sequences or treat sequence availability as ALT support.

The ordered taxon IDs and names in `HUMAN_LINEAGE` are the fixed human target's
NCBI ancestry from Eukaryota through Homo, including intermediate clades.
Membership derives from archived Stage 1 lineage: the deepest known ancestor
also establishes membership in its broader ancestors. No downstream NCBI
lookup is performed. `All selected` is the unfiltered baseline; unresolved
taxonomy contributes only there. Empty clades remain visible with zero retained
alleles and an undefined gnomAD fraction. Category positions are not evolutionary
distances. Homo can be empty because selected orthologs are non-human.

Candidate Profile reuses these curves to show unique retained allele counts.
Its separate ortholog curve counts distinct selected NCBI ortholog Gene IDs
across target genes, before alignment and independently of strategy; it does
not count species, alignment rows, or sum duplicate gene-context observations.

The combined filter explorer applies all four thresholds on a finite grid.
Within each allele, target gene and strategy, retain exact ALT supporters in
the selected clade and then remove SNV supporters at a called indel distance
less than or equal to the selected radius. Radius zero disables proximity.
A strategy qualifies at the selected minimum count of surviving orthologs.
The same gene must supply every qualifying strategy counted toward the
strategy minimum. Different gene contexts may pass independently and
retention counts a canonical allele once if any eligible gene passes. In an
individual strategy view the strategy minimum is disabled. The zero-threshold
point is the cohort baseline. Counts are aggregated across disjoint genomic
blocks. The sparse supporter profile stores `lineage_depth:passing_radius:count`
buckets separated by semicolons. Each bucket counts distinct ortholog Gene IDs.
It preserves the association between lineage and proximity.
The grid streams the grouped signatures in signature order and computes the
threshold bins once for each variant type and signature per block. Counts and
lookup statuses are accumulated separately for each cohort.
The Pareto frontier maximizes retention and gnomAD overlap among successful
lookups. Tied settings remain selectable. A minimum retention target chooses
the highest gnomAD fraction, breaking ties by greater retention.

Retention's fixed denominator is all candidate alleles in the selected cohort
for that strategy. Its numerator includes failed gnomAD lookups. The gnomAD
fraction is found / (found + not found) among retained alleles; failed lookups
are excluded and shown separately on hover. An empty eligible denominator
produces a missing fraction, not zero. Presence in gnomAD is population overlap,
not a clinical benignity label or a calibrated measure of calling accuracy.

Candidate retention defaults to a logarithmic threshold axis on `N + 1`, keeping
threshold zero visible; its scale selector can switch to linear. Tick labels
and hover report the original threshold `N`. The gnomAD threshold axis always
uses linear, unshifted `N`. Both fractions remain on linear percentage axes. Taxonomy uses the same ordered
categorical axis in both plots; the numeric scale control is disabled for it.

Indel exclusion retains an SNV if any exact supporting ortholog has no called
insertion or deletion within the selected target-coordinate radius, in the
same gene and strategy. Radius zero is unfiltered; positive integer radii
exclude the adjacent bases around raw indel intervals (an insertion is a
zero-width boundary). Overlapping deletions also exclude the observation.
Raw indels are considered even when they have no canonical variant key.
Records of the same ortholog are pooled because durable support does not retain
event-to-record linkage. This is a proximity filter, not calibrated alignment
confidence. It is unavailable for indel candidates.

Annotation-support preparation derives `snv_indel_clearance_bp`: the largest
passing radius across supporters, capped at `INDEL_CLEARANCE_MAX_BP` in
`analytics/derivations/support.py`; indel rows leave it empty. No nearby indel
passes every displayed radius. Context/consequence selection precedes the
maximum across gene contexts; Union retains its existing strategy exclusion.
Both curves display every integer radius from zero through the cap. Only
analytics caches change; archived pipeline evidence remains immutable.

## Code Owners And Checks

- Input resolution, evidence verification, workspace identity, and artifact
  contracts: `analytics/io/`
- Evidence-derived reusable tables: `analytics/derivations/`,
  `analytics/io/alignment_aggregates.py`, and
  `analytics/io/annotation_support.py`
- Scientific calculations: `analytics/analyses/`
- Presentation only: `analytics/reporting/`
- Orchestration and CLI: `analytics/strategy_report.py`

Run the test matching the changed owner. Cross-boundary changes normally need
`tests/test_analysis_inputs.py`, the relevant cache/analysis test, and
`tests/test_strategy_report.py`. The full environment command is documented
in `run_validation.md`.
