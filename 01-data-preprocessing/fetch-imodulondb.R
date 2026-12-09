# The goal of this script is to download the iModulonDB compendia the pipeline reads, so that nothing about them has to
# be deposited: they are published datasets, and this script fetches the four files of each one that the scripts open.
#
# It is the iModulons counterpart of the download in 02-data-process-imodulons-uncentred.R, which fetches the uncentred
# matrices from pinned GitHub commits. Together they mean that a clone needs no iModulons data of its own: this script
# brings the compendia, 02 brings the uncentred matrices, and from-counts/03-process-imodulons-tables.R builds every
# iModulons table the figures read from the two of them (deposit/README.md).
#
# The URL of every compendium is curated, not guessed: iModulonDB republishes a dataset in place, so the pipeline has to
# pin the copy the paper used, and the path it is served under is not something to infer. One row per compendium in
# sources_file below, with the folder its four files are served from. Where a compendium is no longer served, the script
# names it and the folder to save it into by hand.
#
# This is not a step of run-all.R: it downloads about 1 GB and only has to run once on a machine. A file already there is
# left alone, so rerunning it is cheap and resumes an interrupted download.
#
# Inputs: sources_file (curated, kept with the scripts), and the network
# Output: {data_dir}/{dataset}/ (log_tpm.csv, gene_presence_list.csv, trn.csv, sample_table.csv) for every compendium of
#   imodulons_dataset_dict; data_dir is the deposit's copy when there is one, else {derived_root}imodulondb/
#   (00-utilities/utilities.R)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

sources_file = paste0(revisions_dir, "/01-data-preprocessing/IMODULONDB-SOURCES.tsv")

# The four files of a compendium the pipeline opens:
#   log_tpm.csv            : the X matrix, reference-centred log2(TPM + 1) (from-counts/03 assembles imodulons_x_table from it,
#                            and 02-data-process-imodulons-uncentred.R checks the uncentred matrices against it)
#   gene_presence_list.csv : the iModulon of every gene (membership_table)
#   trn.csv                : the regulators of every gene (trn_table)
#   sample_table.csv       : the project and condition of every sample (imodulons_sample_table, 00-utilities/expression.R)
dataset_files = c("log_tpm.csv", "gene_presence_list.csv", "trn.csv", "sample_table.csv")

fetch = function(url, target){
  # Downloads a file when missing or empty (an interrupted download leaves an empty file), as 02 does for the matrices
  if (file.exists(target) && file.size(target) > 0) return("kept")
  status = tryCatch({ download.file(url, target, quiet = TRUE); "downloaded" },
                    error = function(e) paste0("FAILED (", str_squish(conditionMessage(e)), ")"))
  if (file.exists(target) && file.size(target) == 0) { file.remove(target); return("FAILED (empty)") }
  status
}

# The curated sources -----

# dataset   : the dataset folder name, as imodulons_dataset_dict gives it
# base_url  : the folder the dataset's four files are served from, with no trailing slash
# note      : free text, e.g. the version or the date the URL was checked
if (!file.exists(sources_file))
  stop("Well, no ", sources_file, ".\nIt needs one row per compendium, with columns dataset, base_url and note:\n  ",
       paste(imodulons_dataset_dict, collapse = "\n  "))

sources = read_tsv(sources_file, show_col_types = FALSE, comment = "#")
missing_columns = setdiff(c("dataset", "base_url"), names(sources))
assertthat::assert_that(length(missing_columns) == 0,
                        msg = paste("Well,", sources_file, "has no column", paste(missing_columns, collapse = ", ")))

wanted = tibble(species = names(imodulons_dataset_dict), dataset = unname(imodulons_dataset_dict))
sources = wanted %>% left_join(sources, by = "dataset")
unlisted = sources %>% filter(is.na(base_url) | !nzchar(base_url))
if (nrow(unlisted) > 0) {
  message("These compendia have no base_url in ", basename(sources_file), ", so they are not fetched:")
  unlisted %>% select(species, dataset) %>% print(n = 20)
  message("Add their folder URL to the file, or save their four files into ", data_dir, "{dataset}/ by hand.\n")
}

# Download every compendium -----

dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
message("Compendia into ", data_dir, "\n")

empty_report = tibble(species = character(), dataset = character(), file = character(), status = character())

report = sources %>%
  filter(!is.na(base_url), nzchar(base_url)) %>%
  pmap_dfr(function(species, dataset, base_url, ...){
    into = file.path(data_dir, dataset)
    dir.create(into, showWarnings = FALSE, recursive = TRUE)
    statuses = map_chr(dataset_files, ~ fetch(paste0(str_remove(base_url, "/$"), "/", .x), file.path(into, .x)))
    message(sprintf("  %-28s %s", dataset, paste(sprintf("%s: %s", dataset_files, statuses), collapse = "; ")))
    tibble(species, dataset, file = dataset_files, status = statuses)
  })
if (nrow(report) == 0) report = empty_report   # nothing listed yet: the summary below still has its columns

# What is missing -----

failed = report %>% filter(str_starts(status, "FAILED"))
message(sprintf("\n%d files: %d downloaded, %d already there, %d failed; %d compendia not listed",
                nrow(report), sum(report$status == "downloaded"), sum(report$status == "kept"), nrow(failed),
                nrow(unlisted)))

if (nrow(failed) > 0) {
  message("\nThese files could not be downloaded. iModulonDB may have moved or renamed the dataset: find it, correct\n",
          "the base_url in ", basename(sources_file), ", or save the file into the folder named below.")
  failed %>% transmute(dataset, file, folder = file.path(data_dir, dataset), status) %>% print(n = 60, width = 200)
} else if (nrow(unlisted) == 0) {
  message("\nEvery compendium is there. Next: Rscript 01-data-preprocessing/from-counts/03-process-imodulons-tables.R")
}
