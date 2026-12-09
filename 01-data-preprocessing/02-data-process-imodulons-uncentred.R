# The goal of this script is to rebuild the iModulons expression table from uncentred log-TPM matrices.
# The iModulonDB log_tpm.csv files are the X matrices given to ICA: log2(TPM + 1) centred on a reference
# condition within each project (iModulonMiner; Sastry et al. 2024, PLoS Comput Biol 20:e1012546), so they
# cannot be used for expression levels or CLR. The uncentred matrices of the same compendia are published in
# the iModulon GitHub repositories (commits pinned in the sources sheet). For each dataset, this script:
#   1. downloads the uncentred log2(TPM + 1) matrix (and the gene or sample tables needed to label it)
#   2. puts it on the gene ids of the compendium used in the paper and keeps the compendium's samples
#   3. with --check, checks that it is the same data: X - log2(TPM + 1) is one offset per gene and project, so samples
#      of a project share the same offset profile and the samples collapse into one group per project (data that do not
#      match leave one group per sample). That check needs every compendium's published X matrix, which the deposit does
#      not carry, and it is a property of the matrices rather than of a run: it was done once and its result is recorded
#      in the sources sheet. Without --check the script says so and skips it.
#   4. computes TPM, rank percentile and CLR per sample, in the format of E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED
# Datasets without a public uncentred matrix are listed in the `unavailable` sheet and left out.

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

index_table = imodulons_index_table   # 00-utilities: the gene ids and the sample ids of every compendium (from-counts/03)
x_table = imodulons_x_table           # 00-utilities: the published X matrices, needed only for S. enterica and --check
run_check = "--check" %in% commandArgs(trailingOnly = TRUE)   # redo the offset check: it needs every compendium's X matrix
sources_dir = paste0(derived_root, "imodulondb-uncentred/")   # the downloads are cached here, and not under data_root, which
                                                              # on a clone is the read-only deposit
output_file = imodulons_transcripto_table   # 00-utilities: preprocessing_dir, outside results/
checks_file = paste0(tables_dir, "IMODULONS-SUMMARY-TRANSCRIPTO-SOURCES.tsv")    # what this script writes about each
                                                                                 # source, and not the sheet it reads

# Sources: IMODULONS-UNCENTRED-SOURCES.xlsx, next to this script (curated by hand, kept with the scripts; read directly,
# no upload):
#   sources     : one row per uncentred matrix (per strain for the S. enterica core compendium): GitHub repository,
#                 pinned commit, path, how its rows map to the compendium's gene ids, the gene or sample table
#                 needed for that, and whether it covers all samples of the compendium
#   unavailable : paper datasets without a public uncentred matrix (left out)
sources_file = paste0(revisions_dir, "01-data-preprocessing/IMODULONS-UNCENTRED-SOURCES.xlsx")

offset_digits = 3          # offsets rounded before grouping samples (offsets are equal to < 1e-7 within a project)
max_singletons = 0.05      # at most 5% of samples alone in their offset group (one group per sample when data do not match)

raw_url = function(repository, commit, path) paste0("https://raw.githubusercontent.com/", repository, "/", commit, "/", path)

read_log_tpm = function(file){
  # uncentred log2(TPM + 1), genes x samples, first column = gene id
  read_csv(file, show_col_types = FALSE, name_repair = "minimal") %>% dplyr::rename(im_gene_id = 1) %>% mutate(im_gene_id = as.character(im_gene_id))
}

to_long = function(wide) wide %>% gather(key = run_accession, value = log_tpm, -im_gene_id)

offset_groups = function(log_tpm, x){
  # groups samples by their offset profile (X - log2(TPM + 1) over all genes)
  x %>%
    inner_join(log_tpm, by = c("im_gene_id", "run_accession")) %>%
    mutate(offset = round(x - log_tpm, offset_digits)) %>%
    arrange(im_gene_id) %>%
    group_by(run_accession) %>%
    summarize(profile = paste(offset, collapse = ",")) %>%
    count(profile) %>%
    summarize(groups = n(), singletons = sum(n == 1), samples = sum(n))
}

match_strain_to_core = function(strain_wide, x, projects){
  # S. enterica core compendium: strain locus tags -> core ids, by identical within-project profiles
  # (centring within a project removes the iModulonDB offset, so a strain gene and its core gene become identical)
  key = function(long) long %>%
    inner_join(projects, by = "run_accession") %>%
    group_by(im_gene_id, project) %>% mutate(value = round(value - mean(value), 6)) %>% ungroup() %>%
    arrange(run_accession) %>% group_by(im_gene_id) %>% filter(sum(abs(value)) > 1e-3) %>%
    summarize(key = paste(value, collapse = ","))
  shared = intersect(names(strain_wide), unique(x$run_accession))
  key(x %>% filter(run_accession %in% shared) %>% select(im_gene_id, run_accession, value = x)) %>% dplyr::rename(core_id = im_gene_id) %>%
    inner_join(key(strain_wide %>% select(im_gene_id, all_of(shared)) %>% to_long() %>% dplyr::rename(value = log_tpm)), by = "key", relationship = "many-to-many") %>%
    group_by(core_id) %>% filter(n() == 1) %>% ungroup() %>%
    select(core_id, im_gene_id)
}

# Load the sources -----

sources = readxl::read_excel(sources_file, sheet = "sources", col_types = "text")

assertthat::assert_that(all(c("reference", "dataset", "strain", "repository", "commit", "path", "gene_ids", "side_path", "all_samples") %in% names(sources)),
                        msg = paste0("sources sheet: missing column(s); found ", paste(names(sources), collapse = ", ")))
sources = sources %>%
  mutate(file = paste0(sources_dir, dataset, ifelse(is.na(strain), "", paste0("-", strain)), ".csv"),
         side_file = ifelse(is.na(side_path), NA, paste0(sources_dir, dataset, "-", basename(side_path))),
         all_samples = as.logical(all_samples))
unavailable = readxl::read_excel(sources_file, sheet = "unavailable", col_types = "text")

assertthat::assert_that(!any(duplicated(sources$file)), !any(sources$dataset %in% unavailable$dataset))
assertthat::assert_that(all(sources$gene_ids %in% c("as is", "gene_info order", "old locus tags", "strain to core")))
unavailable

# Download the uncentred matrices -----

fetch = function(url, file){
  # Downloads a file when missing or empty (an interrupted download leaves an empty file), and checks it is not empty
  if (!file.exists(file) || file.size(file) == 0) download.file(url, file, quiet = TRUE)
  assertthat::assert_that(file.size(file) > 0, msg = paste0("Well, empty download: ", file, " (", url, "); check the path and commit in the sources sheet"))
}

dir.create(sources_dir, showWarnings = FALSE, recursive = TRUE)
for (k in seq_len(nrow(sources))){
  fetch(raw_url(sources$repository[k], sources$commit[k], sources$path[k]), sources$file[k])
  if (!is.na(sources$side_path[k])) fetch(raw_url(sources$repository[k], sources$commit[k], sources$side_path[k]), sources$side_file[k])
}

# The gene and sample ids of each compendium, which is all that is needed to keep its genes and samples
index = read_tsv(index_table, show_col_types = FALSE)
assertthat::assert_that(nrow(index) > 0, msg = paste("Well, the compendium index is empty:", index_table))

# The X matrices, as far as they are there: S. enterica needs them to map its strain ids to the core ids, and --check
# needs them for every compendium
x_all = if (file.exists(x_table))
  read_tsv(x_table, show_col_types = FALSE) %>% select(reference, im_gene_id = Geneim, run_accession, x = expr) else NULL
if (is.null(x_all)) message("no ", x_table, ": the offset check is skipped and S. enterica cannot be mapped")
if (run_check) assertthat::assert_that(!is.null(x_all), msg = paste("Well, --check needs the X matrices:", x_table))

gff = read_tsv(gff_table, show_col_types = FALSE)

# Build the expression table -----

imodulons_transcripto = NULL
checks = NULL
for (d in unique(sources$dataset)){
  message(paste0("Processing ", d, "..."))
  src = sources %>% filter(dataset == d)
  ref = unique(src$reference)
  genes_ref = index %>% filter(dataset == d, kind == "gene") %>% pull(id)
  samples_ref = index %>% filter(dataset == d, kind == "sample") %>% pull(id)
  assertthat::assert_that(length(genes_ref) > 0,
                          msg = paste0(d, ": not in the compendium index (", index_table, "). from-counts/03 indexes the\n",
                                       "  compendia of imodulons_dataset_dict and of this sheet: rerun it if the sheet has changed"))
  x = if (is.null(x_all)) NULL else x_all %>% filter(reference == ref)

  # Uncentred log2(TPM + 1) on the compendium's gene ids
  if (unique(src$gene_ids) == "gene_info order"){
    # gene ids were dropped from the file (integer index); rows follow the repository's gene table
    gene_info = read_csv(src$side_file, show_col_types = FALSE)
    log_tpm_wide = read_log_tpm(src$file) %>% mutate(im_gene_id = gene_info[[1]])
  } else if (unique(src$gene_ids) == "old locus tags"){
    # compendium ids are old locus tags; the repository's gene table lists them (comma-separated) for each new id
    alias = read_csv(src$side_file, show_col_types = FALSE) %>%
      select(new_id = 1, old_locus_tag) %>%
      separate_rows(old_locus_tag, sep = "%2C") %>%
      filter(old_locus_tag %in% genes_ref)
    log_tpm_wide = read_log_tpm(src$file) %>%
      left_join(alias, by = c("im_gene_id" = "new_id")) %>%
      mutate(im_gene_id = ifelse(is.na(old_locus_tag), im_gene_id, old_locus_tag)) %>%
      select(-old_locus_tag)
  } else if (unique(src$gene_ids) == "strain to core"){
    # one matrix per strain, mapped to the core ids; samples are disjoint between strains. This is the one compendium
    # whose X matrix is needed: the mapping is made by matching within-project profiles, so the deposit carries it
    assertthat::assert_that(!is.null(x) && nrow(x) > 0,
                            msg = paste0(d, ": its X matrix is needed to map the strain ids to the core ids (", x_table, ")"))
    projects = read_csv(unique(src$side_file), show_col_types = FALSE) %>% select(run_accession = 1, project)
    log_tpm_wide = map(src$file, ~ {
      strain_wide = read_log_tpm(.x)
      map_core = match_strain_to_core(strain_wide, x, projects)
      strain_wide %>% inner_join(map_core, by = "im_gene_id") %>% select(-im_gene_id) %>% dplyr::rename(im_gene_id = core_id) %>%
        select(im_gene_id, any_of(samples_ref))
    }) %>% reduce(full_join, by = "im_gene_id")
  } else {
    log_tpm_wide = read_log_tpm(src$file)
  }
  assertthat::assert_that(!any(duplicated(log_tpm_wide$im_gene_id)), msg = paste0(d, ": duplicated gene ids"))

  # Keep the compendium's genes and samples
  log_tpm = log_tpm_wide %>%
    filter(im_gene_id %in% genes_ref) %>%
    select(im_gene_id, any_of(samples_ref)) %>%
    to_long()

  n_samples = length(unique(log_tpm$run_accession))
  groups = if (run_check) offset_groups(log_tpm %>% filter(!is.na(log_tpm)), x) else tibble(groups = NA_integer_, singletons = NA_integer_, samples = n_samples)
  checks = rbind(checks, tibble(dataset = d, source = paste(unique(src$repository), collapse = ";"),
                                genes = length(unique(log_tpm$im_gene_id)), genes_compendium = length(genes_ref),
                                samples = n_samples, samples_compendium = length(samples_ref),
                                min_log_tpm = min(log_tpm$log_tpm, na.rm = T), missing = sum(is.na(log_tpm$log_tpm)),
                                offset_groups = groups$groups, singletons = groups$singletons))

  assertthat::assert_that(min(log_tpm$log_tpm, na.rm = T) >= 0, msg = paste0(d, ": negative values, the matrix is centred"))
  assertthat::assert_that(!all(as.logical(src$all_samples)) || n_samples == length(samples_ref), msg = paste0(d, ": samples missing from the uncentred matrix"))
  if (run_check)
    assertthat::assert_that(groups$singletons <= max_singletons * groups$samples, msg = paste0(d, ": not the same data as the iModulonDB compendium"))

  # TPM, rank percentile and CLR per sample (CLR of TPM + 1, the pseudocount of the log2(TPM + 1) matrices)
  tmp_normalised = log_tpm %>%
    filter(!is.na(log_tpm)) %>%
    mutate(reference = unique(src$reference), tpm = 2**log_tpm - 1) %>%
    group_by(reference, run_accession) %>%
    arrange(desc(tpm), .by_group = TRUE) %>%
    mutate(rank_percent = ceiling(1:n()/n()*100),
           clr = log_tpm - mean(log_tpm)) %>%    # log2((TPM + 1) / geometric mean), as the log2 CLR of the Picard-T table
    ungroup()

  imodulons_transcripto = rbind(imodulons_transcripto, tmp_normalised)
}

checks %>% print(width = 250)

# Add gene coordinates -----

imodulons_transcripto = imodulons_transcripto %>%
  left_join(gff %>% filter(!is.na(im_gene_id)) %>% select(reference, im_gene_id, Chr = seqid, Start = start, End = end, Strand = strand, Length = length), by = c("reference", "im_gene_id")) %>%
  select(reference, Chr, Geneid = im_gene_id, Start, End, Strand, Length, run_accession, tpm, rank_percent, clr)

imodulons_transcripto %>% group_by(reference) %>% summarize(genes = length(unique(Geneid)), without_coordinates = length(unique(Geneid[is.na(Start)])), samples = length(unique(run_accession)))
imodulons_transcripto %>% group_by(reference, run_accession) %>% summarize(m = mean(clr), .groups = "drop") %>% pull(m) %>% summary()   # CLR is centred per sample

# Write files -----

imodulons_transcripto %>% write_tsv(output_file)
dir.create(dirname(checks_file), showWarnings = FALSE, recursive = TRUE)
# checks_file, never sources_file: this line used to write to the second of the two, which the assignment below the
# first had made the curated input sheet, so every run replaced IMODULONS-UNCENTRED-SOURCES.xlsx with a tsv of these
# check results and the next run could not read its own sources
stopifnot(!startsWith(checks_file, revisions_dir))
checks %>% write_tsv(checks_file)
