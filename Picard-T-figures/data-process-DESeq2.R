# The goal of this script is to generate DESeq2 results

remove(list = ls())

# Libraries -----

library(DESeq2)
library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

# Curated strain assignment:
curated_strain_assignment = googlesheets4::read_sheet(ss = "1HlRD11rCVbQhV9oSYrdiOrGbQCxC6uliqP1EHIERvlo", sheet = "Curated pangenome clustering") %>% select(run_accession, reference = cluster_strain, qc_level)

# Process the RNA-seq data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

# Prepare data for DESeq2 -----

metadata_for_deseq2 = get_sample_metadata(ecoli_rna_seq_normalised) %>%
  select(run_accession, reference, medium, growth, replicate) %>%
  unique %>%
  mutate(run_accession = gsub("-", "_", run_accession),
         medium = gsub(" |,|°", "_", medium)) %>%
  mutate(medium = gsub("_\\+2%_|_\\+_10g/L_", "_", medium),
         condition = paste0(medium, "_at_", growth)) %>%
  mutate(medium = factor(medium, levels = c("LB_37_C", "LB_20_C", "LB_NaCl", "LB_pH_5_25", "LB_pH_8_75", "M9_glucose")),
         growth = factor(growth, levels = c("Expo", "ON")),
         condition = factor(condition, levels = c("LB_37_C_at_Expo", "LB_20_C_at_Expo", "LB_NaCl_at_Expo", "LB_pH_5_25_at_Expo", "LB_pH_8_75_at_Expo", "M9_glucose_at_Expo",
                                                  "LB_37_C_at_ON", "LB_20_C_at_ON", "LB_NaCl_at_ON", "LB_pH_5_25_at_ON", "LB_pH_8_75_at_ON", "M9_glucose_at_ON")))

rna_seq_for_deseq2 = ecoli_rna_seq_normalised %>%
  select(Geneid, counts, run_accession) %>%
  mutate(counts = round(counts),
         run_accession = gsub("-", "_", run_accession)) %>%
  spread(run_accession, counts)

genes_for_deseq2 = ecoli_rna_seq_normalised %>%
  select(Geneid, reference) %>%
  unique

# Process the RNA-seq data -----

aggregated_results = NULL
for (tmp_strain in strains_dict){
  message(tmp_strain)
  # create subsets
  tmp_genes_tbl = genes_for_deseq2 %>% filter(reference == tmp_strain)
  # filter manually to prevent empty comparisons
  tmp_metadata = metadata_for_deseq2 %>% filter(reference == tmp_strain)
  tmp_metadata = droplevels(tmp_metadata)
  # create count data matrix
  tmp_count_data = rna_seq_for_deseq2 %>%
    select(Geneid, tmp_metadata %>% pull(run_accession)) %>%
    filter(Geneid %in% (tmp_genes_tbl %>% pull(Geneid)))
  tmp_count_matrix = as.matrix(tmp_count_data %>% select(-Geneid))
  rownames(tmp_count_matrix) = tmp_count_data$Geneid
  # check that it looks as expected
  assertthat::assert_that(all(tmp_metadata %>% pull(run_accession) == tmp_count_data %>% select(-Geneid) %>% names()))
  # build DESeq2 dataset
  tmp_dds = DESeqDataSetFromMatrix(countData = as.matrix(tmp_count_matrix), 
                                   colData = tmp_metadata, 
                                   design = ~ condition)
  tmp_dds <- DESeq(tmp_dds)
  for (tmp_condition_pairs in combn(levels(tmp_metadata$condition), 2, simplify = FALSE)){
    tmp_deseq2_res <- results(tmp_dds, contrast = c("condition", tmp_condition_pairs[1], tmp_condition_pairs[2]))
    tmp_deseq2_res_tbl = as_tibble(tmp_deseq2_res) %>%
      mutate(Geneid = rownames(tmp_deseq2_res)) %>%
      mutate(condition_1 = tmp_condition_pairs[1],
             condition_2 = tmp_condition_pairs[2]) %>%
      left_join(tmp_genes_tbl)
    aggregated_results = rbind(aggregated_results, tmp_deseq2_res_tbl)
  }
}

aggregated_results %>% write_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-DESEQ2.tsv.gz")
