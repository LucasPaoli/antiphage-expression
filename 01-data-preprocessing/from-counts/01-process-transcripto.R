# The goal of this script is to rebuild the Picard-T expression table every other script reads
# (picardt_runs_table): the counts of the mapping pipeline, variance stabilised, per kb and centred per run.
# It is Picard-T-figures/data-process-transcripto.R of the paper repository, with the paths of this one.
#
# This folder holds the three scripts that build the tables the rest of the pipeline reads, and they are the first
# three steps of run-all.R. Each writes into preprocessing_dir, which every later script then reads in place of the
# published table (paper_table, 00-utilities): this is what lets a clone reproduce the figures from the counts alone
# (deposit/README.md). The deposit carries both ends, the featureCounts summary these read and the tables they write, so a
# reader can start from either.
#
# The recipe, per strain: DESeq2::vst(nsub = 4000) of its runs (blind: no design), back to the count scale (2^VST),
# divided by the gene length in kb, then the log2 centred log-ratio of each run (log2 of x over the geometric mean of
# x). rank_percent is the rank of the gene among the genes of that run, by raw counts per kb, as a percentage
# (1 = the most expressed percent of the genes, 100 = the least).
#
# Input: picardt_counts_table, the featureCounts summary of the 15 strains (primary-analysis/ of the paper repository)
# Output: preprocessing_dir/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz (picardt_runs_table of every later step)
#   reference, Chr, Geneid, Start, End, Strand, Length, run_accession, counts, rank_percent, clr

remove(list = ls())

# Libraries -----

library(tidyverse)
# DESeq2 (Bioconductor)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

output_file = paste0(preprocessing_dir, "E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz")   # read as picardt_runs_table
vst_nsub = 4000   # the genes DESeq2::vst fits the dispersions on, as the paper

# Load input data -----

assertthat::assert_that(file.exists(picardt_counts_table),
                        msg = paste0("Well, the counts are not there: ", picardt_counts_table, " (primary-analysis of the paper)"))
counts_long = read_tsv(picardt_counts_table, show_col_types = FALSE)
required = c("reference", "Chr", "Geneid", "Start", "End", "Strand", "Length", "run_accession", "counts")
assertthat::assert_that(all(required %in% names(counts_long)),
                        msg = paste("Well, the counts are missing:", paste(setdiff(required, names(counts_long)), collapse = ", ")))
strains = sort(unique(counts_long$reference))
message(sprintf("%d strains, %d genes, %d runs", length(strains), n_distinct(counts_long$Geneid), n_distinct(counts_long$run_accession)))

# Variance stabilisation, strain by strain -----

# One strain at a time, as the paper: its runs are the columns, and the transformation is blind (no design)
vst_strain = function(strain){
  wide = counts_long %>%
    filter(reference == strain) %>%
    transmute(Geneid, run_accession, counts = round(counts)) %>%
    pivot_wider(names_from = run_accession, values_from = counts)
  m = as.matrix(wide %>% select(-Geneid))
  rownames(m) = wide$Geneid
  mode(m) = "integer"
  vst = DESeq2::vst(m, nsub = min(vst_nsub, nrow(m)))   # nsub genes for the dispersion fit
  as_tibble(vst, rownames = "Geneid") %>%
    pivot_longer(-Geneid, names_to = "run_accession", values_to = "log2_vst") %>%
    mutate(reference = strain, vst_counts = 2 ^ log2_vst, .before = 1)
}

vst_long = map_dfr(strains, vst_strain)
message(sprintf("%d values transformed", nrow(vst_long)))

# The table the pipeline reads -----

normalised = counts_long %>%
  left_join(vst_long, by = c("reference", "Geneid", "run_accession")) %>%
  mutate(counts_per_kb = vst_counts / (Length / 1000),
         raw_counts_per_kb = counts / (Length / 1000)) %>%
  arrange(desc(raw_counts_per_kb)) %>%
  group_by(reference, run_accession) %>%
  mutate(rank_percent = ceiling(seq_len(n()) / n() * 100),
         clr = log2(counts_per_kb) - mean(log(counts_per_kb)) / log(2)) %>%   # log2(x / geometric mean of x)
  ungroup()
assertthat::assert_that(!anyNA(normalised$clr), msg = "Well, a run has no CLR: a gene of the counts has no VST value")

# A gene with no read in a run keeps a CLR, because the variance stabilisation floors it: this is what the table of
# the paper does, and the check the paper printed
with(normalised, table(counts > 0, vst_counts > 0)) %>% print()
normalised %>% group_by(reference) %>%
  summarize(runs = n_distinct(run_accession), genes = n_distinct(Geneid), median_clr = median(clr), .groups = "drop") %>%
  print(n = 20)

output = normalised %>% select(reference, Chr, Geneid, Start, End, Strand, Length, run_accession, counts, rank_percent, clr)

dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
write_tsv(output, output_file)
message("written: ", output_file)
