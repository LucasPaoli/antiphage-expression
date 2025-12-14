# The goal of this script is to look at the medcorr between defense and plasmids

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

plasmids_genes = get_plasmid_genes()

# Read & process the input data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

assertthat::assert_that(!any(ecoli_rna_seq_normalised %>% select(reference, run_accession) %>% unique %>% mutate(d = duplicated(run_accession)) %>% pull(d)))

ecoli_rna_seq_normalised_annotated = ecoli_rna_seq_normalised %>%
  left_join(ecoli_annotations) %>%
  left_join(ecoli_defenses)

plasmids_conjugaison_expression = plasmids_genes %>% 
  filter(!is.na(annotation_conjscan)) %>%
  select(reference, plasmid, Geneid) %>%
  left_join(ecoli_rna_seq_normalised %>% select(Geneid, clr, run_accession)) %>%
  group_by(reference, run_accession, plasmid) %>%
  summarize(clr = median(clr)) %>%
  ungroup() %>%
  filter(!is.na(run_accession))

defense_sys_expression = ecoli_rna_seq_normalised %>%
  select(reference, Geneid, run_accession, clr) %>%
  filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system)) %>%
  group_by(reference, run_accession, defense_system) %>%
  summarize(clr = median(clr)) %>%
  ungroup()

# Explore defense-plasmid corr taking the medcorr of median gene sets -----

# loop over strains
ecoli_rna_seq_defense_plasmid_medcorr = NULL
ecoli_rna_seq_defense_plasmid_control = NULL
for (s in strains_dict){
  # prepare data
  tmp_input_full = ecoli_rna_seq_normalised %>%
    filter(reference == s) %>%
    select(Geneid, run_accession, clr)
  
  tmp_spread_def = defense_sys_expression %>%
    filter(reference == s) %>%
    spread(key = defense_system, value = clr)
  
  tmp_spread_plasmid = plasmids_conjugaison_expression %>%
    filter(reference == s) %>%
    spread(key = plasmid, value = clr)
  
  if (nrow(tmp_spread_plasmid) == 0) next
  
  tmp_spread_control = tmp_input_full %>%
    spread(key = Geneid, value = clr)
  
  tmp_matrix_def = tmp_spread_def %>% select(-run_accession, -reference) %>% as.matrix()
  row.names(tmp_matrix_def) = tmp_spread_def %>% pull(run_accession)
  
  tmp_matrix_plasmid = tmp_spread_plasmid %>% select(-run_accession, -reference) %>% as.matrix()
  row.names(tmp_matrix_plasmid) = tmp_spread_plasmid %>% pull(run_accession)
  
  tmp_matrix_control = tmp_spread_control %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_control) = tmp_spread_control %>% pull(run_accession)
  
  assertthat::assert_that(all(row.names(tmp_matrix_plasmid) == row.names(tmp_matrix_def)))
  assertthat::assert_that(all(row.names(tmp_matrix_plasmid) == row.names(tmp_matrix_control)))
  
  # Compute corr
  tmp_medcorr = WGCNA::cor(tmp_matrix_plasmid, tmp_matrix_def)
  tmp_medcorr_tbl = as_tibble(tmp_medcorr) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(reference = s, .before = 1)
  
  tmp_medcorr_control = WGCNA::cor(tmp_matrix_plasmid, tmp_matrix_control)
  tmp_medcorr_control_tbl = as_tibble(tmp_medcorr_control) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(defense_system = "control") %>%
    mutate(reference = s, .before = 1)
  
  ecoli_rna_seq_defense_plasmid_medcorr = rbind(ecoli_rna_seq_defense_plasmid_medcorr, tmp_medcorr_tbl)
  ecoli_rna_seq_defense_plasmid_control = rbind(ecoli_rna_seq_defense_plasmid_control, tmp_medcorr_control_tbl)
}

# Summary plot =====

ecoli_rna_seq_defense_plasmid_medcorr %>%
  ggplot() +
  geom_boxplot(aes(x = corr, y = fct_reorder(paste0(reference, ":", marker), corr, median))) +
  xlab("Correlation to plasmids") +
  xlim(-1, 1) +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ecoli_rna_seq_defense_plasmid_medcorr %>%
  ggplot() +
  geom_violin(aes(x = corr, y = "plasmids"), color = "grey85", fill = "grey85", alpha = .2, data = ecoli_rna_seq_defense_plasmid_control) +
  geom_violin(aes(x = corr, y = "plasmids"), color = "grey40", fill = NA) +
  geom_jitter(aes(x = corr, y = "plasmids"), height = 0.4, width = 0, size = 0.5, color = "grey40") +
  xlim(-1, 1) +
  xlab("Correlation to plasmids") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-8-plasmid-summary.pdf", height = 50, width = 80, unit = "mm")  

wilcox.test(ecoli_rna_seq_defense_plasmid_control$corr, ecoli_rna_seq_defense_plasmid_medcorr$corr)
wilcox.test(ecoli_rna_seq_defense_plasmid_control %>% filter(reference == "ECOR-44") %>% pull(corr), ecoli_rna_seq_defense_plasmid_medcorr %>% filter(reference == "ECOR-44") %>% pull(corr))
wilcox.test(ecoli_rna_seq_defense_plasmid_control %>% filter(reference != "ECOR-44") %>% pull(corr), ecoli_rna_seq_defense_plasmid_medcorr %>% filter(reference != "ECOR-44") %>% pull(corr))


ecoli_rna_seq_defense_plasmid_medcorr %>% 
  filter(reference == "ECOR-44") %>%
  ggplot() +
  geom_violin(aes(x = corr, y = "plasmids"), color = "grey85", fill = "grey85", alpha = .2, data = ecoli_rna_seq_defense_plasmid_control %>% filter(reference == "ECOR-44")) +
  geom_violin(aes(x = corr, y = "plasmids"), color = "grey40", fill = NA) +
  geom_jitter(aes(x = corr, y = "plasmids"), height = 0.4, width = 0, size = 0.5, color = "grey40") +
  xlim(-1, 1) +
  xlab("Correlation to plasmid") +
  ggtitle("ECOR-44") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

explore_correlations_defense_to_genes("IAI46-contig_1_CAS_Class1-Subtype-I-F_14", plasmids_genes %>% filter(plasmid == "contig_3" & reference == "IAI46" & !is.na(annotation_conjscan)) %>% pull(Geneid)) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ylab("Plasmid expression") +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-8-plasmid-example.pdf", height = 80, width = 80, unit = "mm")  

plasmids_conjugaison_expression %>%
  ggplot() +
  geom_density(aes(x = clr), color = "grey40", fill = NA) +
  xlab("plasmid structural expression") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  xlim(-10, 10) +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-3-plasmid-expression.jpg", height = 40, width = 70, unit = "mm")  
