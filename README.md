# Environment and physiology shape antiviral system expression

This branch holds the analysis code of the paper. It reads the data record and reproduces the figures, the result
tables and every number quoted in the Results. It is written from the `main` branch by a script and is never edited
directly, so a fix belongs on `main`.

## Running it

Download the record, doi:10.5281/zenodo.17929710, and unpack the archives side by side. That DOI resolves to the
latest version; the version this code was tested against is doi:10.5281/zenodo.24988805, which is the one to use to
reproduce the paper exactly. Point one variable at the folder the archives make and run the pipeline.

```
export REVISIONS_DATA=/path/to/deposit
Rscript run-all.R --dry-run
Rscript run-all.R
```

The dry run resolves every input and reports anything missing, without writing. The full run takes a few hours and
writes to `../results/`, beside this repository, unless `REVISIONS_OUTPUT` says otherwise.

`environment.yaml` is the Python environment of the sequence analysis steps. The R packages are listed at the top of
each script.

## What comes out

`results/figures/` holds one folder per figure, with a PDF per panel at the size it is drawn at in the paper. The
final layout of each figure was assembled by hand from those panels.

`results/tables/` holds the result tables and `statistics.txt`, which prints every number quoted in the Results
beside the value the tables hold. The record carries the same tables under `reference/`, so a rerun can be compared
against the run behind the paper.

## What is not here

The primary analysis, which turned the sequencing reads into the counts the pipeline starts from, is documented in
`01-data-preprocessing/primary-analysis/`. It needs the raw reads from ENA and a cluster, and its configuration
holds placeholders rather than paths. The record carries the counts it produced.

The five supplementary tables are curated by hand. The record holds them as `supplementary-tables/`, as they were
when the paper was written, and the pipeline reads them from there.

## The paper

The preprint is doi:10.64898/2025.12.14.694197. The data record is doi:10.5281/zenodo.17929710, which always
resolves to its latest version.
