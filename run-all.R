# The goal of this script is to run the local steps of the pipeline in order (README, Run order), each in its own R or
# Python session, with one log per script, stopping at the first error. Local = everything but the two steps that need
# many CPUs and run on the server (02-transcriptional-units/01 OpDetect TUs, 03 RBS / promoter scores): their results are
# read in place from the NAS (mounted on the Mac: server_dir, 00-utilities), as are the coverage bedgraphs. Python steps
# run with REVISIONS_PYTHON (default python3: the active conda environment, environment-local.yml).
#   Rscript run-all.R                       every step
#   Rscript run-all.R 07 08                 the steps of folders 07 and 08 only
#   Rscript run-all.R --from 06             from folder 06 to the end
#   Rscript run-all.R --dry-run             the steps that would run
#   Rscript run-all.R --shown               only the correlation options the figures show (fast; 00-utilities options_mode)
#   Rscript run-all.R --compose             no step: the panels and the numbers, from what the last runs have written
#
# Logs: {output_root}logs/{date}/{nn}-{script}.log, and run-all.log (one line per step: status, minutes)
# After the steps: the panels of the figures, and the numbers of the Results (results/tables/statistics.txt)

suppressMessages(library(tidyverse))
source(here::here("00-utilities/utilities.R"))   # shared paths (output_root)

steps = c(
  # From the counts up: these three rebuild the tables the rest of the pipeline reads, into derived_root. They are what
  # lets a clone reproduce the figures from the featureCounts summary alone (deposit/README.md). 02 takes about six minutes:
  # one DESeq2 fit per strain and every pair of its conditions.
  "01-data-preprocessing/from-counts/01-process-transcripto.R",
  "01-data-preprocessing/from-counts/02-process-deseq2.R",
  "01-data-preprocessing/from-counts/03-process-imodulons-tables.R",
  "01-data-preprocessing/01-picardt-correlations.R",
  "01-data-preprocessing/02-data-process-imodulons-uncentred.R",
  "01-data-preprocessing/03-compute-GC.py",
  "01-data-preprocessing/04-sos-experiment.R",   # the SOS induction experiment (NAS: sos_dir), DESeq2
  "01-data-preprocessing/06-suppl-figure-1-transforms.R",   # Suppl. Figure 1 (DESeq2, picardt_runs_table)
  "02-transcriptional-units/02-benchmark-opdetect-regulondb.py",
  "02-transcriptional-units/04-defense-tu-tables.R",
  "01-data-preprocessing/05-website-tables.R",   # out of folder order: it reads the TUs written just above
  "02-transcriptional-units/05-defense-tu-correlations.R",
  "02-transcriptional-units/06-figure-2hi-defense-tu-correlations.R",
  "02-transcriptional-units/07-suppl-figure-2ab-defense-tus.R",
  "02-transcriptional-units/08-suppl-figure-2d-system-median.R",
  "02-transcriptional-units/cbass-locus/01-cbass-figure-tables.py",
  "02-transcriptional-units/cbass-locus/02-figure-cbass-tu-uncoupling.R",
  "02-transcriptional-units/cbass-locus/03-suppl-figure-3b-cbass-pairs.R",
  "02-transcriptional-units/cbass-locus/04-check-cbass-correlations.R",
  "03-gene-sets/0-prep-gene-sets.R",
  "03-gene-sets/figure-gene-sets.R",
  "04-imodulons/0-prep-imodulons.R",
  "04-imodulons/figure-imodulons.R",
  "04-imodulons/figure-imodulons-global-local.R",
  "04-imodulons/figure-1-imodulons-genomes.R",
  "05-marker-vignettes/sigma-factors/0-prep-sigma-factors.R",
  "05-marker-vignettes/sigma-factors/figure-sigma-factors.R",
  "05-marker-vignettes/growth/0-prep-growth.R",
  "05-marker-vignettes/growth/figure-growth.R",
  "05-marker-vignettes/qs/0-prep-qs.R",
  "05-marker-vignettes/qs/figure-qs.R",
  "05-marker-vignettes/mge/0-prep-mge.R",
  "05-marker-vignettes/mge/figure-mge.R",
  "05-marker-vignettes/sos/0-prep-sos.R",
  "05-marker-vignettes/sos/figure-sos.R",
  "05-marker-vignettes/sos/figure-sos-qc.R",
  "05-marker-vignettes/proxies/0-prep-proxies.R",   # competing proxies: reads the marker tables of the vignettes above
  "05-marker-vignettes/proxies/figure-proxies.R",
  "06-at-rich-silencing/hns-knockouts/0-prep-hns.R",
  "06-at-rich-silencing/hns-knockouts/figure-hns.R",
  "06-at-rich-silencing/salt/0-prep-salt-vignettes.R",
  "06-at-rich-silencing/salt/figure-salt-vignettes.R",
  "07-local-regulation/0-prep-TF-data.R",          # writes the TF reporter Sheet, read by the next two
  "07-local-regulation/0-prep-islands.R",
  "07-local-regulation/figure-4-islands.R",
  "07-local-regulation/figure-4-tf-reporter.R",
  "07-local-regulation/0-prep-homologs.R",         # suppl.: the same systems across strains (preprint Figure 4a-d)
  "07-local-regulation/figure-homologs.R",
  "08-figures/figure-1/figure-1fgh-picardt-genomes.R",
  "08-figures/figure-1/figure-1j-picardt-heatmap.R",
  "08-figures/figure-2/figure-2adf-picardt-expression.R",
  "08-figures/figure-3/figure-3g-deseq2.R",
  "08-figures/figure-3/figure-3abcdef-examples.R",
  "08-figures/figure-3/figure-3h-spatial.R",   # published spatial data (Wang et al.): REVISIONS_SPATIAL_TABLE
  "08-figures/figure-5/figure-5ab-crispr-expression.R",
  "08-figures/figure-5/figure-5c-crispr-interference.R")   # the repeated CRISPR interference assays (curated Sheet), no test
invisible(assertthat::assert_that(all(file.exists(paste0(revisions_dir, steps))), msg = "Well, a step of run-all.R is not in the repository"))
needs_coverage = "02-transcriptional-units/cbass-locus/02-figure-cbass-tu-uncoupling.R"   # the condition bedgraphs
needs_regulondb_tus = "02-transcriptional-units/02-benchmark-opdetect-regulondb.py"   # RegulonDB TUSet.tsv, Python paths
needs_tu_results = c("02-transcriptional-units/02-benchmark-opdetect-regulondb.py", "02-transcriptional-units/04-defense-tu-tables.R",
                     "02-transcriptional-units/05-defense-tu-correlations.R", "02-transcriptional-units/08-suppl-figure-2d-system-median.R",
                     "02-transcriptional-units/cbass-locus/01-cbass-figure-tables.py", "07-local-regulation/0-prep-TF-data.R")   # the TU
                     # results only: on the NAS or in a local copy (00-utilities tu_local_candidates; the two Python
                     # steps resolve the same two folders themselves, since they do not source utilities.R)
needs_sos = "01-data-preprocessing/04-sos-experiment.R"   # the SOS experiment's counts and metadata (NAS, sos_dir)
r_packages = c("01-data-preprocessing/04-sos-experiment.R" = "DESeq2",   # Bioconductor packages of a step
               "05-marker-vignettes/sos/0-prep-sos.R" = "poolr",                     # CRAN, Fisher's method (00-utilities fisher_p)
               "08-figures/figure-3/figure-3g-deseq2.R" = "poolr",
               "08-figures/figure-3/figure-3abcdef-examples.R" = "poolr",
               "01-data-preprocessing/06-suppl-figure-1-transforms.R" = "DESeq2",
               "04-imodulons/figure-1-imodulons-genomes.R" = "treemapify",      # CRAN, as the preprint's Figure 1C and 1G
               "08-figures/figure-1/figure-1fgh-picardt-genomes.R" = "treemapify",
               "08-figures/figure-1/figure-1j-picardt-heatmap.R" = "scico",          # CRAN, the vik palette of Figure 1J
               "08-figures/figure-3/figure-3h-spatial.R" = "ggforce",               # CRAN, the biofilm layers of Figure 3H
               "08-figures/figure-5/figure-5c-crispr-interference.R" = "broom, emmeans")   # CRAN (MASS ships with R)
bioconductor_packages = "DESeq2"   # the others are on CRAN (install.packages)
python_modules = c("01-data-preprocessing/03-compute-GC.py" = "Bio",
                   "02-transcriptional-units/02-benchmark-opdetect-regulondb.py" = "numpy, polars",
                   "02-transcriptional-units/cbass-locus/01-cbass-figure-tables.py" = "Bio, polars, RNA")
python = Sys.getenv("REVISIONS_PYTHON", "python3")

# Steps to run -----

args = commandArgs(TRUE)
dry_run = "--dry-run" %in% args
shown = "--shown" %in% args   # only the options the figures show (REVISIONS_OPTIONS=shown, 00-utilities): fast iterations
panels = "--panels" %in% args   # compose the panels although this run is a subset of the steps
compose_only = "--compose" %in% args   # the phases after the steps, on their own: no step runs
args = setdiff(args, c("--shown", "--panels", "--compose"))
from_value = if ("--from" %in% args) args[which(args == "--from") + 1] else character()
unknown = setdiff(args, c("--dry-run", "--from", from_value)) %>% discard(~ str_detect(.x, "^[0-9]{1,2}$"))
if (length(unknown) > 0 || (length(from_value) == 1 && !str_detect(from_value, "^[0-9]{1,2}$")))
  stop("Well, arguments not understood: ", paste(c(unknown, from_value[!str_detect(from_value, "^[0-9]{1,2}$")]), collapse = " "),
       "\nUse folder numbers (13 14), --from <number>, --shown, --panels, --compose and/or --dry-run",
       " (in zsh, a # in a typed command is not a comment)")
folder_of = str_extract(steps, "^[0-9]+")
selected = if ("--from" %in% args) {
  from = args[which(args == "--from") + 1]
  as.integer(folder_of) >= as.integer(from)
} else if (length(setdiff(args, "--dry-run")) > 0) {
  folder_of %in% str_pad(setdiff(args, "--dry-run"), 2, pad = "0")
} else rep(TRUE, length(steps))
to_run = steps[selected]
# --compose is the two phases after the steps, run on their own: the panels from whatever is in panels_dir, the
# numbers from whatever is in tables_dir. Neither reruns a step, so neither needs the NAS, a compendium or Python,
# and a folder of steps redrawn an hour ago is composed into the figures without being run again.
if (compose_only){
  if (length(setdiff(args, "--dry-run")) > 0)
    stop("Well, --compose runs no step, so it takes no folder number and no --from: it composes what is on disk")
  to_run = character()
}
# Composing is a step of its own, and the last one. It takes every ready row of the registry from whatever is in
# panels_dir, so after a run of one folder it reports every other folder's panels as missing, which reads as a failure
# of that run. So it follows a full run, and a subset asks for it with --panels
compose_panels = panels || compose_only || all(steps %in% to_run)
if (compose_only)
  cat("No step (--compose): the panels of the registry from ", panels_dir, ",\n  and the numbers of the Results from ",
      tables_dir, "\n", sep = "") else
  cat(sprintf("%d steps, %s:\n", length(to_run), ifelse(shown, "only the options the figures show (--shown)", "every correlation option")),
      paste0("  ", to_run, "\n"), sep = "")

# Checks before running: the NAS, and the Python modules of the Python steps
problems = character()
if (any(to_run %in% needs_coverage) && !dir.exists(coverage_dir))
  problems = c(problems, sprintf("the condition bedgraphs are not reachable (%s): mount the NAS, unpack the deposit, or set REVISIONS_COVERAGE", coverage_dir))
if (any(to_run %in% needs_regulondb_tus) && !file.exists(regulondb_tus_table))
  problems = c(problems, sprintf("the RegulonDB transcription units are not reachable (%s): mount the NAS, or unpack the deposit and point REVISIONS_DATA at it", regulondb_tus_table))
if (any(to_run %in% needs_tu_results) && !file.exists(paste0(tu_results_dir, "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")))
  problems = c(problems, sprintf("the TU results are not reachable (%s): mount the NAS, or copy them to one of\n    %s",
                                 tu_results_dir, paste(tu_local_candidates, collapse = "\n    ")))
if (any(to_run %in% needs_sos) && !file.exists(paste0(sos_dir, "metadata.tsv")))
  problems = c(problems, sprintf("the SOS experiment is not reachable (%s): mount the NAS, unpack the deposit, or set REVISIONS_SOS", sos_dir))

# The iModulons tables are deposited, so a tree with the deposit and no compendia skips the step that rebuilds them
# rather than failing: that step is how the tables are checked, not how the figures are drawn (deposit/README.md, rung 3)
needs_compendia = "01-data-preprocessing/from-counts/03-process-imodulons-tables.R"
if (needs_compendia %in% to_run &&
    !any(file.exists(paste0(data_dir, imodulons_dataset_dict, "/gene_presence_list.csv")))){
  message("Skipping ", needs_compendia, ": no compendium under ", data_dir, "\n",
          "  The tables it rebuilds are in the deposit and are read from there. To rebuild them instead, fetch the\n",
          "  compendia with 01-data-preprocessing/fetch-imodulondb.R, or set REVISIONS_IMODULONDB.")
  to_run = setdiff(to_run, needs_compendia)
}
for (pkg in "matrixStats")   # 00-utilities row_medians, so every step: installed with DESeq2, but declared here too
  if (!requireNamespace(pkg, quietly = TRUE))
    problems = c(problems, sprintf("every step needs the R package %s: install.packages(\"%s\")", pkg, pkg))
for (step in intersect(to_run, names(r_packages)))
  for (pkg in str_split(r_packages[[step]], ",\\s*")[[1]])
    if (!requireNamespace(pkg, quietly = TRUE))
      problems = c(problems, sprintf("%s needs the R package %s: %s(\"%s\")", step, pkg,
                                     ifelse(pkg %in% bioconductor_packages, "BiocManager::install", "install.packages"), pkg))
for (step in intersect(to_run, names(python_modules))){
  ok = suppressWarnings(system2(python, c("-c", shQuote(paste("import", python_modules[[step]]))), stdout = FALSE, stderr = FALSE)) == 0
  if (!ok) problems = c(problems, sprintf("%s needs the Python modules %s (%s): activate the conda environment that has them (environment-local.yml), or set REVISIONS_PYTHON",
                                          step, python_modules[[step]], python))
}
if (length(problems) > 0) cat("\nNot ready:\n", paste0("  ", problems, "\n"), sep = "")
if (dry_run) quit(save = "no")
if (length(problems) > 0) stop("Well, fix the above first (or run other folders)")

# Run -----

log_dir = paste0(output_root, "logs/", Sys.Date(), "/")
if (length(to_run) > 0) dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)   # --compose writes no log
summary_log = paste0(log_dir, "run-all.log")
# The Supplementary Table 1 check and the error stream of the statistics are run output rather than result tables, so
# they go beside the logs. statistics.txt itself stays in tables_dir: the deposit carries it under reference/.
report_dir = log_dir
dir.create(report_dir, showWarnings = FALSE, recursive = TRUE)
rscript = file.path(R.home("bin"), "Rscript")
for (i in seq_along(to_run)){
  step = to_run[i]
  log = paste0(log_dir, sprintf("%02d-", which(steps == step)), str_replace_all(step, "/", "_"), ".log")
  start = Sys.time()
  paths = c(paste0("REVISIONS_OUTPUT=", output_root), paste0("REVISIONS_SERVER=", server_dir), paste0("REVISIONS_DATA=", data_root),   # the same folders for Python
            paste0("REVISIONS_DERIVED=", derived_root),
            paste0("REVISIONS_OPTIONS=", ifelse(shown, "shown", Sys.getenv("REVISIONS_OPTIONS", "all"))))   # and for R
  status = system2(ifelse(str_ends(step, "\\.py"), python, rscript), shQuote(paste0(revisions_dir, step)), stdout = log, stderr = log, env = paths)
  minutes = as.numeric(difftime(Sys.time(), start, units = "mins"))
  line = sprintf("%s  %-6s %5.1f min  %s", format(Sys.time(), "%H:%M:%S"), ifelse(status == 0, "ok", "FAILED"), minutes, step)
  cat(line, "\n"); write(line, summary_log, append = TRUE)
  if (status != 0) {
    cat("\nLast lines of", log, ":\n"); cat(tail(readLines(log), 15), sep = "\n")
    stop("Stopped at ", step, " (the next steps may depend on it)")
  }
}
if (length(to_run) > 0) cat("All", length(to_run), "steps ran; logs in", log_dir, "\n")

# Draw the panels of the paper -----

# Every step above saves its plots as objects; this turns them into the panels of the figures, at the size each one is
# drawn in the paper (00-utilities/figure-panels.R holds which panel comes from where, and says what is left to do)
if (compose_panels) {
  source(paste0(revisions_dir, "00-utilities/figure-panels.R"))
  render_panels()
} else
  message("\nPanels not composed: this run was ", length(to_run), " of the ", length(steps), " steps, and composing\n",
          "  takes every panel of the registry from ", panels_dir, ", so it would report the panels of the steps\n",
          "  left out as missing. Run every step, or add --panels to compose from what is there now.")

# Check Supplementary Table 1 against the inputs it was curated from -----

# The table is the one curated source of the defense annotation, and the figures read its system_localization rather
# than recomputing it, so this checks it has not drifted from the geNomad output and the contig classes. Like the
# statistics below it is not a step of the list: it reads a Sheet and the genomes, and reports rather than stopping.
table_1_report = paste0(report_dir, "check-suppl-table-1.txt")
dir.create(dirname(table_1_report), showWarnings = FALSE, recursive = TRUE)
table_1_status = system2("Rscript", shQuote(paste0(revisions_dir, "00-utilities/check-suppl-table-1.R")),
                         stdout = table_1_report, stderr = table_1_report)   # the script reports with message()
if (table_1_status == 0) cat("Supplementary Table 1 checked in", table_1_report, "\n") else
  cat("check-suppl-table-1.R found a disagreement; see", table_1_report, "\n")

# Recompute the numbers of the Results -----

# One section per numeric claim of the paper, from the tables the steps above have written (it reruns nothing). It is
# not a step of the list: it reads their outputs, so it comes last, and a claim whose table is missing prints a line
# saying so rather than stopping the run.
statistics_report = paste0(tables_dir, "statistics.txt")
dir.create(dirname(statistics_report), showWarnings = FALSE, recursive = TRUE)
statistics_status = system2("Rscript", shQuote(paste0(revisions_dir, "00-utilities/print-statistics.R")),
                            stdout = statistics_report,
                            stderr = paste0(report_dir, "statistics.err"))
if (statistics_status == 0) cat("Statistics of the Results in", statistics_report, "\n") else
  cat("print-statistics.R failed; see", paste0(report_dir, "statistics.err"), "\n")
