# The goal of this script is to rebuild the DESeq2 table every other script reads (deseq2_table): every pair of the
# 12 conditions of a strain, tested on its own counts. It is Picard-T-figures/data-process-DESeq2.R of the paper
# repository, with the paths and the dictionaries of this one.
#
# The second of the three steps this folder contributes to run-all.R: see 01-process-transcripto.R. Running it on its
# own overwrites an input of the figure
# writes into preprocessing_dir, which the figure scripts then read in place of the published table (paper_table,
# 00-utilities). One DESeq2 fit per strain and every pair of its conditions: about six minutes for the 15 strains,
# 500 runs and 66 pairs of the paper.
#
# One DESeqDataSet per strain, design ~ condition on the 12 medium-by-phase conditions, and then every pair of the
# conditions that strain has. deseq2_orient() (00-utilities) keeps the pairs the figures use: each medium against
# LB 37 C within a phase, and overnight against exponential within a medium.
#
# Inputs: picardt_runs_table (its counts column) and the run curation (suppl_table_2_ss, tab "Pangenome-based
#   curation"): only the runs of qc_levels are tested, as the paper
# Output: preprocessing_dir/E.COLI-SUMMARY-DESEQ2.tsv.gz (deseq2_table of the figure scripts)
#   reference, Geneid, condition_1, condition_2, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj

remove(list = ls())

# Libraries -----

library(tidyverse)   # and DESeq2 (Bioconductor), called with DESeq2:: (attached, it masks dplyr::count and others)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

output_file = paste0(preprocessing_dir, "E.COLI-SUMMARY-DESEQ2.tsv.gz")   # read as deseq2_table
qc_levels = c("good", "okay")   # as 01-data-preprocessing/01-picardt-correlations.R

# The condition names of the DESeq2 table: {medium}_at_{growth}, the medium as deseq2_medium_labels names it
deseq2_condition_levels = as.vector(outer(names(deseq2_medium_labels), c("Expo", "ON"), paste, sep = "_at_"))

# Load input data -----

curation = read_curated(ss = suppl_table_2_ss, sheet = "Pangenome-based curation") %>%
  select(run_accession, reference = cluster_strain, qc_level)
runs = read_tsv(picardt_runs_table, show_col_types = FALSE) %>%
  select(reference, Geneid, run_accession, counts) %>%
  inner_join(curation, by = c("run_accession", "reference")) %>%
  filter(qc_level %in% qc_levels)
message(sprintf("%d runs of %d strains pass the QC", n_distinct(runs$run_accession), n_distinct(runs$reference)))

# The condition and the growth phase of every run, from its name (picardt_condition, medium_dict: 00-utilities)
metadata = runs %>%
  distinct(reference, run_accession) %>%
  mutate(medium_code = str_extract(run_accession, "M[0-9]+"),
         growth = if_else(str_ends(run_accession, "ON"), "ON", "Expo"),
         medium = names(deseq2_medium_labels)[match(unname(medium_dict[medium_code]), deseq2_medium_labels)],
         condition = factor(paste0(medium, "_at_", growth), levels = deseq2_condition_levels),
         deseq_name = str_replace_all(run_accession, "-", "_"))
assertthat::assert_that(!anyNA(metadata$condition),
                        msg = paste("Well, these runs have no condition:", paste(head(metadata$run_accession[is.na(metadata$condition)]), collapse = ", ")))
metadata %>% count(condition) %>% print(n = 20)

# One DESeqDataSet per strain, then every pair of its conditions -----

strain_contrasts = function(strain){
  meta = metadata %>% filter(reference == strain) %>% droplevels()
  wide = runs %>%
    filter(reference == strain) %>%
    transmute(Geneid, deseq_name = str_replace_all(run_accession, "-", "_"), counts = round(counts)) %>%
    pivot_wider(names_from = deseq_name, values_from = counts) %>%
    select(Geneid, all_of(meta$deseq_name))
  m = as.matrix(wide %>% select(-Geneid))
  rownames(m) = wide$Geneid
  mode(m) = "integer"
  assertthat::assert_that(identical(colnames(m), meta$deseq_name), msg = paste("Well, the runs of", strain, "are not in the order of the metadata"))

  dds = DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(countData = m, colData = meta, design = ~ condition), quiet = TRUE)
  pairs = combn(levels(meta$condition), 2, simplify = FALSE)
  message(sprintf("  %s: %d genes, %d runs, %d pairs", strain, nrow(m), ncol(m), length(pairs)))
  map_dfr(pairs, function(pair){
    res = DESeq2::results(dds, contrast = c("condition", pair[1], pair[2]))
    as_tibble(res) %>% mutate(reference = strain, Geneid = rownames(res), condition_1 = pair[1], condition_2 = pair[2], .before = 1)
  })
}

contrasts = map_dfr(sort(unique(metadata$reference)), strain_contrasts)
message(sprintf("%d rows: %d strains, %d pairs of conditions", nrow(contrasts), n_distinct(contrasts$reference),
                n_distinct(paste(contrasts$condition_1, contrasts$condition_2))))

# The contrasts the figures use must be among them (deseq2_orient: 00-utilities)
kept = contrasts %>% deseq2_orient()
assertthat::assert_that(nrow(kept) > 0, msg = "Well, none of the contrasts of Figure 3 is in the table")
kept %>% count(comparison, medium) %>% print(n = 20)

output = contrasts %>% select(reference, Geneid, condition_1, condition_2, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj)

dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
write_tsv(output, output_file)
message("written: ", output_file)
