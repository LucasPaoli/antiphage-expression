# The goal of this script is to look at the medcorr between defense and transposasess

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

# Curated strain assignment:
curated_strain_assignment = googlesheets4::read_sheet(ss = "1HlRD11rCVbQhV9oSYrdiOrGbQCxC6uliqP1EHIERvlo", sheet = "Curated pangenome clustering") %>% select(run_accession, reference = cluster_strain, qc_level)

ecoli_defenses = get_ecoli_defense()
ecoli_annotations = get_bakta_annotations_from_gff()

# Read & process the input data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

assertthat::assert_that(!any(ecoli_rna_seq_normalised %>% select(reference, run_accession) %>% unique %>% mutate(d = duplicated(run_accession)) %>% pull(d)))

ecoli_rna_seq_normalised_annotated = ecoli_rna_seq_normalised %>%
  left_join(ecoli_annotations) %>%
  left_join(ecoli_defenses)

transposases_expression_combined = ecoli_rna_seq_normalised_annotated %>% 
  filter(grepl("[T|t]ransposase", Product)) %>%
  select(reference, Product, Geneid, clr, run_accession) %>%
  group_by(reference, run_accession) %>%
  summarize(clr = median(clr),
            transposases = "transposases") %>%
  ungroup() %>%
  filter(!is.na(run_accession))

transposases_expression = ecoli_rna_seq_normalised_annotated %>% 
  filter(grepl("[T|t]ransposase", Product)) %>%
  select(reference, transposases = Product, Geneid, clr, run_accession) %>%
  group_by(reference, run_accession, transposases) %>%
  summarize(clr = median(clr)) %>%
  ungroup() %>%
  filter(!is.na(run_accession))

#transposases_expression = transposases_expression_combined # Uncomment to use all together

defense_sys_expression = ecoli_rna_seq_normalised %>%
  select(reference, Geneid, run_accession, clr) %>%
  filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system)) %>%
  group_by(reference, run_accession, defense_system) %>%
  summarize(clr = median(clr)) %>%
  ungroup()

# Explore defense-transposases corr taking the medcorr of median gene sets -----

# loop over strains
ecoli_rna_seq_defense_transposases_medcorr = NULL
ecoli_rna_seq_defense_transposases_control = NULL
for (s in strains_dict){
  # prepare data
  tmp_input_full = ecoli_rna_seq_normalised %>%
    filter(reference == s) %>%
    select(Geneid, run_accession, clr)
  
  tmp_spread_def = defense_sys_expression %>%
    filter(reference == s) %>%
    spread(key = defense_system, value = clr)
  
  tmp_spread_transposases = transposases_expression %>%
    filter(reference == s) %>%
    spread(key = transposases, value = clr)
  
  if (nrow(tmp_spread_transposases) == 0) next
  
  tmp_spread_control = tmp_input_full %>%
    spread(key = Geneid, value = clr)
  
  tmp_matrix_def = tmp_spread_def %>% select(-run_accession, -reference) %>% as.matrix()
  row.names(tmp_matrix_def) = tmp_spread_def %>% pull(run_accession)
  
  tmp_matrix_transposases = tmp_spread_transposases %>% select(-run_accession, -reference) %>% as.matrix()
  row.names(tmp_matrix_transposases) = tmp_spread_transposases %>% pull(run_accession)
  
  tmp_matrix_control = tmp_spread_control %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_control) = tmp_spread_control %>% pull(run_accession)
  
  assertthat::assert_that(all(row.names(tmp_matrix_transposases) == row.names(tmp_matrix_def)))
  assertthat::assert_that(all(row.names(tmp_matrix_transposases) == row.names(tmp_matrix_control)))
  
  # Compute corr
  tmp_medcorr = WGCNA::cor(tmp_matrix_transposases, tmp_matrix_def)
  tmp_medcorr_tbl = as_tibble(tmp_medcorr) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(reference = s, .before = 1)
  
  tmp_medcorr_control = WGCNA::cor(tmp_matrix_transposases, tmp_matrix_control)
  tmp_medcorr_control_tbl = as_tibble(tmp_medcorr_control) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(defense_system = "control") %>%
    mutate(reference = s, .before = 1)
  
  ecoli_rna_seq_defense_transposases_medcorr = rbind(ecoli_rna_seq_defense_transposases_medcorr, tmp_medcorr_tbl)
  ecoli_rna_seq_defense_transposases_control = rbind(ecoli_rna_seq_defense_transposases_control, tmp_medcorr_control_tbl)
}

# Summary plot =====

ecoli_rna_seq_defense_transposases_medcorr %>%
  ggplot() +
  geom_boxplot(aes(x = corr, y = fct_reorder(marker, corr, median))) +
  xlab("Correlation to transposases") +
  xlim(-1, 1) +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ecoli_rna_seq_defense_transposases_medcorr %>%
  group_by(marker) %>%
  summarize(medcorr = median(corr),
            refs = paste0(unique(reference), collapse = ';')) %>%
  View()

wilcox.test(ecoli_rna_seq_defense_transposases_control$corr, ecoli_rna_seq_defense_transposases_medcorr %>% filter(grepl("IS30 transposase", marker)) %>% pull(corr))
wilcox.test(ecoli_rna_seq_defense_transposases_control$corr, ecoli_rna_seq_defense_transposases_medcorr$corr)

ecoli_rna_seq_defense_transposases_medcorr %>% filter(grepl("IS30 transposase", marker)) %>% View()

ecoli_rna_seq_defense_transposases_medcorr %>% 
  filter(grepl("IS30 transposase", marker)) %>%
  ggplot() +
  geom_violin(aes(x = corr, y = marker), color = "grey85", fill = "grey85", alpha = .2, data =  ecoli_rna_seq_defense_transposases_control %>% filter(grepl("IS30 transposase", marker))) +
  geom_violin(aes(x = corr, y = marker), color = "grey40", fill = NA) +
  geom_jitter(aes(x = corr, y = marker), height = 0.4, width = 0, size = 0.5, color = "grey40") +
  geom_point(aes(x = corr, y = marker), size = 1, color = "red", data = ecoli_rna_seq_defense_transposases_medcorr %>% filter(grepl("IS30 transposase", marker) & defense_system == "BW25113-contig_1_Hachiman_1")) +
  xlim(-1, 1) +
  xlab("Correlation to IS30 transposases") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())


ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3k-transposases-summary.pdf", height = 25, width = 40, unit = "mm")  

explore_correlations_defense_to_genes("BW25113-contig_1_Hachiman_1", ecoli_rna_seq_normalised_annotated %>% filter(grepl("IS30 transposase", Product)) %>% pull(Geneid) %>% unique) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ylab("Transposases expression") +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p.adjust("0.000926338373165658", n = nrow(ecoli_rna_seq_defense_transposases_medcorr %>% filter(grepl("IS30 transposase", marker))))
round(4.724326, digits = 2)*10**-2

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3k-transposases-example.pdf", height = 40, width = 40, unit = "mm")  

ggplot() +
  geom_density(aes(x = clr), color = "grey70", fill = NA, data = ecoli_rna_seq_normalised_annotated %>% filter(grepl("[T|t]ransposase", Product))) +
  geom_density(aes(x = clr), color = "grey40", fill = NA, data = transposases_expression_combined) +
  geom_density(aes(x = clr), color = "grey10", fill = NA, data = ecoli_rna_seq_normalised_annotated %>% filter(grepl("IS30 transposase", Product))) +
  xlab("Transposases expression") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  xlim(-10, 10) +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-transposases-expression.jpg", height = 40, width = 70, unit = "mm")  
