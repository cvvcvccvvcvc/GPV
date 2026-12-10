# GAPH v2

GAPH v2 is a Nextflow pipeline that aligns human genes with their orthologs
in other species. It reports sequence differences as candidate variants on
the human reference genome (GRCh38.p14) and records which orthologs and
alignment methods support each candidate. You can compare those candidates
with clinical classifications from ClinVar, allele frequencies from gnomAD,
and predicted consequences from Ensembl VEP.

## Run locally

You'll need Micromamba, internet access, and three reference files from NCBI.
Download the [GRCh38.p14 gene annotation](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gff.gz),
the [GRCh38 ClinVar VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz),
and its [tabix index](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi).
Keep the index next to the VCF.

From the repository root, create the environment once, then run the
ten-gene example with your reference file paths.

```bash
micromamba create --yes -f envs/controller.yml

micromamba run -n gaph-v2-controller nextflow run . \
  --ids_file assets/inputs/gene_ids/panel_10_genes.txt \
  --target_annotation_gff3 /path/to/GCF_000001405.40_GRCh38.p14_genomic.gff.gz \
  --clinvar_vcf /path/to/clinvar.vcf.gz \
  --outdir results/panel10
```

For your own panel, supply a text file with one human NCBI Gene ID per line
and choose a new output directory. On the ITMO cluster, use the
[cluster launch guide](docs/pipeline_launch.md).

## Results

In `results/panel10/`, the annotated candidate tables are under
`annotation/variant_annotations/`. To see which orthologs support a sequence
difference, look in `alignment/`. The human reference sequences and metadata
for the selected orthologs are in `fetch/`.

To compare alignment methods and see how support varies across species,
[build an HTML report](docs/report_generation.md) from a completed run.
