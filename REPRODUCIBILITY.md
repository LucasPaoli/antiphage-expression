# Reproducibility audit

What this repository reproduces of the paper, what it reads from elsewhere, and what is missing. Written against
`main` at `4d49894` and `LucasPaoli/antiphage-expression` at `d0d650b`.

The aim is not a figure rebuilt to the pixel by one command: the figures are composed by hand from the panels, and
some panels are finished by hand. The aim is that every number and every panel of the paper has one script that
produces it, from inputs that are archived and named.

## 1. What is reproduced today

| | state |
|---|---|
| Figure panels | all 74 rows of `00-utilities/figure-panels.R`, written at the size each is drawn at in the paper |
| Data behind the panels | one result table per panel of the registry, named after the panels it feeds (`README.md`) |
| Parameters and thresholds | `PARAMETERS.md`, one section per script |
| Numbers quoted in the text | 46 sections in `00-utilities/print-statistics.R`, one per numeric claim, each printing the published value beside the value the tables hold |
| Supplementary tables | not produced: all five are curated Google Sheets, and the deposit carries a snapshot of them |
| Pipeline coverage | 56 of the 62 scripts of the numbered folders are steps of `run-all.R` |

The six scripts outside `run-all.R` are outside it correctly: the two server steps that need many CPUs
(`02-transcriptional-units/01` and `03`), the sequencing QC step (`01-data-preprocessing/00-run-complexity.R` and
`.py`), and `08-figures/figure-5/crispr-at-follow-up.R`, which is exploratory. `fetch-imodulondb.R` downloads about
1 GB and runs once per machine. `print-statistics.R` is not a step either, but `run-all.R` runs it after the panels,
since it reads the steps' outputs and reports a missing table rather than stopping.

The `prod` branch is what a reader gets. `00-utilities/build-prod.R` writes it from this one: it reads the data
record instead of the local and server paths, and leaves out the deposit builders. It is generated and never edited,
so every fix belongs here.

### Panels drawn outside the code, on purpose

| panel | how |
|---|---|
| 1A | the 11 species of the iModulons database, drawn by hand |
| 1E | phylogeny of the 15 strains, rendered from a tree built outside both repositories |
| 1I | the design of the conditions, drawn by hand |
| 4A | the schematic of an island regulator, drawn by hand |
| Suppl. 5 | the treemap of the BW25113 defense systems and the schematic of the spatial sampling, both drawn by hand |
| 3H | the two plots come from the script; the broken axis, the significance stars and the CRISPR-Cas split are added when the panel is composed |

These are out of the registry on purpose, so that a panel missing from it is always something to fix. 1E is the gap
of the five: the tree is in neither repository and nothing records how it was built. The alignment, the tool and the
tree file belong in the deposit, even if the rendering stays manual.

## 2. Code still to port from the original repository

Of the 32 scripts of `antiphage-expression`, 11 are ported or already here, 15 are superseded by the vignettes this
repository rebuilt, and 6 are not ported.

The 15 superseded ones are the per-panel correlation scripts of the preprint, each replaced by the folder that now
covers it: `figure-2a-rank-abundance.R`, `figure-2f-gene-defense-log2fc.R` and
`figure-2hijk-gene-correlations-defenses.R` (→ `08-figures/figure-2`, `02-transcriptional-units/06`);
`figure-3i-correlations-growth.R`, `figure-3j-correlations-QS.R`, `figure-3m-correlations-DNA-damage.R`,
`figure-3k-correlations-prophage.R`, `figure-3l-correlations-transposases.R`,
`suppl-figure-8-correlations-plasmids.R` and `suppl-figure-8-correlations-prophage-v2.R` (→ the four
`05-marker-vignettes`); `figure-4abc-correlations-islands.R` and `figure-4ghij-correlations-types.R` (→
`07-local-regulation`); `figure-2eg-imodulons-rank-log2fc.R`, `suppl-figure-3-rank-CLR.R`,
`figure-4-imodulons-islands.R` and `figure-4-regulators.R` (→ `04-imodulons`); and
`suppl-figure-4-gene-correlations.R` (→ panel C of Suppl. 2).

The six not ported are all upstream: they build the tables this repository reads, and together they are the gap
between "the tables are archived" and "the tables can be rebuilt from the reads".

| script | builds | read here as |
|---|---|---|
| `primary-analysis/transcriptomics-snake.py`, `transcriptomics-rules-coli.smk`, `scripts/combine-featurecounts.R` | reads → `SUMMARY-15-STRAINS-feature-counts-summary.tsv.gz` | the input of the next one |
| `Picard-T-figures/data-process-transcripto.R` | counts → `E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz` | `picardt_runs_table` |
| `Picard-T-figures/data-process-DESeq2.R` | → `E.COLI-SUMMARY-DESEQ2.tsv.gz` | `deseq2_table` |
| `iModulons-db-figures/data-process-imodulons.R` | → the five `IMODULONS-SUMMARY-*` tables | `defenses_table`, `gff_table`, `membership_table`, `trn_table`, `imodulons_x_table` |

`01-data-preprocessing/from-counts/01` and `02` rebuild `picardt_runs_table` and `deseq2_table`, and `03` rebuilds
three of the four iModulons tables from the iModulonDB files and the reference genomes. The fourth,
`IMODULONS-DEFENSES-SUMMARY`, comes from a DefenseFinder run and stays an input of the deposit.
`01-data-preprocessing/primary-analysis/` documents the Snakemake pipeline that made the counts; running it needs
the reads from ENA and a cluster.

Two things are still to port. `data-process-islands.R` writes the candidate islands into the islands tabs of
Supplementary Table 1, which are then curated by hand; the curation cannot be reproduced, the candidates can, and
the script belongs next to `07-local-regulation/0-prep-islands.R`. The paper's `rank_percent` column is read by no
script here, because the figures rank genes by their median CLR across conditions, which is what their axes say.

**Note on the transformation.** The paper's table uses `DESeq2::vst(matrix, nsub = 4000)`, the fast parametric fit,
which the port keeps and which Suppl. Figure 1 documents. `vst_clr()` in `00-utilities` calls
`varianceStabilizingTransformation()`, which fits the dispersions on every gene, and keeps that for the SOS
experiment, which has its own counts and far fewer genes.

## 3. The data deposit

`00-utilities/inputs.R` traces everything the pipeline reads from outside the repository. `deposit/DEPOSIT.md` maps
every deposited file to the scripts that read it, and `deposit/README.md` says why each one is there and how the
record is built. `Rscript 00-utilities/data-manifest.R` writes the sizes and checksums, which is why they are not in
this file.

Three things are deliberately not deposited. The raw reads are at ENA and cited in the manuscript. The uncentred
iModulon matrices are downloaded on demand from GitHub commits pinned in the sources Sheet, which is reproducible as
it stands, though depositing the cache would guard against those repositories moving. Everything `run-all.R`
regenerates into `{derived_root}processed/` is left out. RegulonDB and the Wang et al. supplement, by contrast, are
third-party tables redeposited with their provenance rather than cited alone, so that a release change cannot move
the figures.

The five curated Sheets are each a supplementary table of the paper, which is the point: `bundle-deposit.R` writes
their snapshot into every record as `supplementary-tables/`, so the deposited tables can stand in for the live
Sheets.

## 4. What is not reproduced, ranked

1. **The supplementary tables are not produced by the repository.** All five are curated Sheets and the curation
   cannot be rebuilt. The snapshot in the record archives what the manuscript used; what is missing is a script that
   exports the tabs as the supplementary files themselves.
2. **The table-building scripts of section 2** are the difference between a deposit of tables and a pipeline from
   the reads.
3. **Figure 1E** has no record of how the tree was built.
4. **The deposit stops at the counts.** `paper_table()` falls back to the paper's own processed expression and
   DESeq2 tables, which the deposit does not stage, so that fallback only resolves on the authoring machine. It is
   harmless, because the first two steps write the preferred copy before anything reads it, but it means a reader
   cannot skip them. Depositing those two tables would let someone go straight to the figures.

Settled since this audit was first written: the numbers of the Results are covered by the 46 sections of
`print-statistics.R`, computed from the result tables, with four kinds of claim deliberately left out and named in
the script's header; the homology figure is Suppl. Figure 16, in the registry and cited from the CRISPR section; the
`Suppl. Table X` placeholders are gone from the manuscript; and the three path changes the audit asked for are made,
so an unpacked deposit works without mounting anything.
