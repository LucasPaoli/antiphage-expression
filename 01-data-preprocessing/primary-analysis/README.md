# The primary analysis

This folder documents how the Picard-T read counts were made. It is not a step of `run-all.R` and nothing in the
repository calls it. The counts it produces are an input of the deposit, as
`transcriptomics/ecoli/SUMMARY-15-STRAINS-feature-counts-summary.tsv.gz`, and the analysis starts from them.

Running it needs the raw reads, which are at ENA, and a cluster. Reproducing the paper does not, because the deposit
carries the counts.

## The steps

| Rule | What it does |
|---|---|
| `fastq_qc` | bbduk: adapters, phiX, then quality and length trimming |
| `align` | bwa against the strain's own assembly |
| `featurecount` | featureCounts over the Bakta annotation |
| `merge` | `scripts/combine-featurecounts.R` joins the per-run tables into one per strain |

`transcriptomics-snake.py` builds the targets, one per accession and strain, and includes
`transcriptomics-rules-coli.smk`.

## The paths

`config.yaml` holds the four directories, the project and dataset names, and the strain list. The Snakefile and the
rules read them from there, so they are identical on every branch of this repository. On the production branch the
paths are placeholders.

Each strain has a `{strain}.list` of run accessions in `{seq_dir}/{dataset}/`, and a `{strain}.list.addendum` when
runs were reassigned to it after the first pass.
