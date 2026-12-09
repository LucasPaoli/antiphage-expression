# The goal of this script is to process the SOS induction experiment (new RNA-seq of the revision; Reviewer 1, 2a): does
# inducing the SOS response change defense system expression? (the causal test of the SOS vignette, 05-marker-vignettes/sos).
# Strains, runs and conditions come from the experiment's metadata (metadata.tsv: run_accession, Strain, Condition), the
# contrasts from 00-utilities (sos_contrasts: H2O2 vs untreated, w vs wo; recA from a plasmid vs the empty vector, precA
# vs pV), each run in every strain whose runs include both conditions. Every run is kept (no run exclusion).
#
# Counts: featureCounts per run and feature (feature-counts-summary.tsv.gz, server pipeline of the experiment, run with
# --fraction: reads overlapping several features or mapping to several places count as fractions). DESeq2 and the VST
# need integers: the fractional counts are rounded to the nearest integer (at most 0.5 read per gene and run).
# Genes: the CDS of the Bakta annotation of each strain (genome_dir, as Picard-T); the other features (rRNA, tRNA,
# tmRNA, ncRNA, ...) enter the QC only.
#   CLR: per strain, DESeq2 VST of all its runs, back to counts, per kb, log2 CLR per run (00-utilities vst_clr: the
#        recipe of the Picard-T table, data-process-transcripto.R of the paper)
#   DE : per strain, DESeq2 with design ~ Condition (all the runs of the strain, replicate runs as replicates), the
#        contrasts of sos_contrasts (log2 FC = log2 condition_1 / condition_2), as data-process-DESeq2.R of the paper
#
# Outputs (00-utilities sos_*_table: CLR and DESeq2 in preprocessing_dir, outside results/; QC in results/01), read by 05-marker-vignettes/sos:
#   E.COLI-SOS-CLR.tsv.gz    : per strain, run and CDS: condition, rounded counts, CLR
#   E.COLI-SOS-DESEQ2.tsv.gz : per strain, contrast and CDS: DESeq2 results (baseMean, log2FoldChange, lfcSE, pvalue, padj)
#   qc-sos-sequencing.tsv        : per run, reads by feature type, mapped and total reads (05-marker-vignettes/sos/figure-sos-qc.R)

remove(list = ls())

# Libraries -----

library(tidyverse)   # and DESeq2 (Bioconductor), called with DESeq2:: (attached, it masks dplyr::count and others)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

counts_table = paste0(sos_dir, "feature-counts-summary.tsv.gz")   # featureCounts, every run and feature (reference, Geneid, run_accession, counts, Length)
mapping_table = paste0(sos_dir, "mapping-rate-summary.tsv")       # per run (sample): mapped and total reads
metadata_table = paste0(sos_dir, "metadata.tsv")                  # per run: Strain, Condition

run_key = function(x) str_replace_all(x, "-", "_")   # the run names of the three tables, with "_" for "-" (as the paper's DESeq2 script)
feature_types = c("CDS", "rRNA", "tmRNA", "Other RNAs", "Other")   # QC: reads by feature type (tRNA and ncRNA: other RNAs)

# Load input data -----

metadata = read_tsv(metadata_table, show_col_types = FALSE) %>%
  transmute(run_accession = run_key(run_accession), reference = Strain, condition = Condition)
counts = read_tsv(counts_table, col_select = c(reference, Geneid, run_accession, counts, Length), show_col_types = FALSE) %>%
  mutate(run_accession = run_key(run_accession))
mapping = read_tsv(mapping_table, show_col_types = FALSE) %>%
  transmute(run_accession = run_key(sample), mapped, total)
strains = sort(unique(metadata$reference))
annotations = map_dfr(set_names(strains), ~ read_bakta_features(paste0(genome_dir, .x, "/", .x, "-bakta/", .x, ".gff3")), .id = "reference")   # 00-utilities

# Sanity checks
assertthat::assert_that(!any(duplicated(metadata$run_accession)), msg = "Well, a run is twice in metadata.tsv")
assertthat::assert_that(setequal(metadata$run_accession, unique(counts$run_accession)), msg = "Well, the runs of metadata.tsv and of the counts differ")
assertthat::assert_that(all(metadata$run_accession %in% mapping$run_accession), msg = "Well, a run has no mapping rate")
assertthat::assert_that(all(counts %>% left_join(metadata, by = "run_accession") %>% with(reference.x == reference.y)), msg = "Well, a run is counted on another strain than its metadata")
assertthat::assert_that(mean(unique(counts$Geneid) %in% annotations$Geneid) > 0.99, msg = "Well, the counted features are not the Bakta locus tags of genome_dir")
assertthat::assert_that(all(counts$counts >= 0))

metadata %>% count(reference, condition) %>% pivot_wider(names_from = condition, values_from = n) %>% print()
message(sprintf("fractional counts: %.1f%% of the gene x run values (rounded for DESeq2)", 100 * mean(counts$counts != round(counts$counts))))

# QC: reads by feature type -----

qc = counts %>%
  left_join(annotations %>% select(reference, Geneid, feature), by = c("reference", "Geneid")) %>%
  mutate(type = case_when(feature %in% c("CDS", "rRNA", "tmRNA") ~ feature,
                          feature %in% c("tRNA", "ncRNA") ~ "Other RNAs",
                          .default = "Other")) %>%
  group_by(run_accession, type) %>%
  summarize(counts = sum(counts), .groups = "drop") %>%
  complete(run_accession, type = feature_types, fill = list(counts = 0)) %>%
  left_join(metadata, by = "run_accession") %>%
  left_join(mapping, by = "run_accession") %>%
  select(reference, condition, run_accession, type, counts, mapped, total)
qc %>% group_by(reference, condition, run_accession) %>%
  summarize(total = total[1], assigned = sum(counts), cds = sum(counts[type == "CDS"]), rrna = sum(counts[type == "rRNA"]), .groups = "drop") %>%
  mutate(across(c(assigned, cds, rrna), ~ round(100 * .x / total, 1), .names = "{.col}_percent")) %>% print(n = 100)

# CDS counts, per strain -----

cds = counts %>%
  inner_join(annotations %>% filter(feature == "CDS") %>% select(reference, Geneid, gene_name), by = c("reference", "Geneid")) %>%
  mutate(counts = round(counts))
count_matrix = function(s){
  runs = metadata$run_accession[metadata$reference == s]
  wide = cds %>% filter(reference == s) %>% pivot_wider(id_cols = c(Geneid, Length), names_from = run_accession, values_from = counts)
  m = as.matrix(wide[, runs]); rownames(m) = wide$Geneid
  assertthat::assert_that(!anyNA(m), msg = paste("Well, a CDS is not counted in every run of", s))
  list(counts = m, length_bp = wide$Length, runs = runs)
}

# CLR and DESeq2 -----

clr = list(); deseq2 = list()
for (s in strains){
  x = count_matrix(s)
  storage.mode(x$counts) = "integer"
  clr[[s]] = as_tibble(vst_clr(x$counts, x$length_bp), rownames = "Geneid") %>%   # 00-utilities
    pivot_longer(-Geneid, names_to = "run_accession", values_to = "clr") %>% mutate(reference = s)

  coldata = metadata %>% filter(reference == s) %>% mutate(condition = factor(condition)) %>% as.data.frame()
  rownames(coldata) = coldata$run_accession
  assertthat::assert_that(identical(rownames(coldata), colnames(x$counts)))
  dds = DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(countData = x$counts, colData = coldata, design = ~ condition), quiet = TRUE)
  contrasts = sos_contrasts %>% filter(condition_1 %in% coldata$condition, condition_2 %in% coldata$condition)
  message(s, ": ", nrow(x$counts), " CDS, ", ncol(x$counts), " runs, contrasts ", paste(contrasts$contrast, collapse = ", "))
  for (i in seq_len(nrow(contrasts))){
    res = DESeq2::results(dds, contrast = c("condition", contrasts$condition_1[i], contrasts$condition_2[i]))
    deseq2[[paste(s, contrasts$contrast[i])]] = as_tibble(as.data.frame(res), rownames = "Geneid") %>%
      mutate(reference = s, contrast = contrasts$contrast[i], condition_1 = contrasts$condition_1[i], condition_2 = contrasts$condition_2[i], .before = 1)
  }
}

genes = cds %>% distinct(reference, Geneid, gene_name, Length)
clr = bind_rows(clr) %>%
  left_join(cds %>% select(reference, Geneid, run_accession, counts), by = c("reference", "Geneid", "run_accession")) %>%
  left_join(metadata %>% select(run_accession, condition), by = "run_accession") %>%
  left_join(genes, by = c("reference", "Geneid")) %>%
  select(reference, run_accession, condition, Geneid, gene_name, Length, counts, clr)
deseq2 = bind_rows(deseq2) %>%
  left_join(genes, by = c("reference", "Geneid")) %>%
  select(reference, contrast, condition_1, condition_2, Geneid, gene_name, Length, baseMean, log2FoldChange, lfcSE, pvalue, padj)

deseq2 %>% mutate(status = de_status(log2FoldChange, padj)) %>%   # 00-utilities
  count(reference, contrast, status) %>% pivot_wider(names_from = status, values_from = n, values_fill = 0) %>% print()

# Write the tables -----

dir.create(preprocessing_dir, showWarnings = FALSE, recursive = TRUE); dir.create(dirname(sos_qc_table), showWarnings = FALSE, recursive = TRUE)
clr %>% write_tsv(sos_clr_table)
deseq2 %>% write_tsv(sos_deseq2_table)
qc %>% write_tsv(sos_qc_table)
