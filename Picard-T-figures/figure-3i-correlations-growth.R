# The goal of this script is to look at the medcorr between gene expressions for growth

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

oric_annotations = googlesheets4::read_sheet(ss = "1Q2VWwzdZSoVWWGEKfBL8p33uKHn4oY_5p6ed74H1sYA", sheet = "Curated chromosomal oriC")

growth_markers_up = c("rplV", "rplD", "rplC", "rpsC", "rpsS", "rplB", "rplP", "rplE", "rplX", "rimM", "rplF", "rplN", "rpsH", "rpsE", "rpsQ", "rplR", "rpsD", "secY", "rplQ", "rplO", "rpsM", "rpoA", "rpsK", "rplA", "rplK", "rplM", "rplJ", "pnp", "mnmC", "rpsG", "tig", "nusG", "tsf", "rpsI", "truB", "purB", "gyrA", "rbfA", "spoU", "rpsB")

# Process the input data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

ecoli_rna_seq_normalised_annotated = ecoli_rna_seq_normalised %>%
  left_join(ecoli_annotations) %>%
  left_join(ecoli_defenses)

# Explore defense-growth medcorr taking the medcorr of median gene sets -----

# loop over strains
ecoli_rna_seq_defense_growth_medcorr = NULL
ecoli_rna_seq_defense_growth_control = NULL
for (s in strains_dict){
  # prepare data
  tmp_input_full = ecoli_rna_seq_normalised %>%
    filter(reference == s) %>%
    select(Geneid, run_accession, clr)
  
  tmp_spread_def = tmp_input_full %>%
    filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
    left_join(ecoli_defenses %>% select(Geneid, defense_system)) %>%
    group_by(run_accession, defense_system) %>%
    summarize(clr = median(clr)) %>%
    ungroup() %>%
    spread(key = defense_system, value = clr)
  
  tmp_spread_growth = tmp_input_full %>%
    left_join(ecoli_annotations %>% select(Geneid, growth_marker = Gene)) %>%
    mutate(marker = case_when(
      growth_marker %in% growth_markers_up ~ "growth_markers",
      Geneid %in% oric_annotations$oriC ~ "oriC"
    )) %>%
    filter(!is.na(marker)) %>%
    group_by(run_accession, marker) %>%
    summarize(clr = median(clr)) %>%
    ungroup() %>%
    spread(key = marker, value = clr)
  
  tmp_spread_control = tmp_input_full %>%
    spread(key = Geneid, value = clr)
  
  tmp_matrix_def = tmp_spread_def %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_def) = tmp_spread_def %>% pull(run_accession)
  
  tmp_matrix_growth = tmp_spread_growth %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_growth) = tmp_spread_growth %>% pull(run_accession)
  
  tmp_matrix_control = tmp_spread_control %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_control) = tmp_spread_control %>% pull(run_accession)
  
  # Compute corr
  tmp_medcorr = WGCNA::cor(tmp_matrix_growth, tmp_matrix_def)
  tmp_medcorr_tbl = as_tibble(tmp_medcorr) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(reference = s, .before = 1)
  
  tmp_medcorr_control = WGCNA::cor(tmp_matrix_growth, tmp_matrix_control)
  tmp_medcorr_control_tbl = as_tibble(tmp_medcorr_control) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(defense_system = "control") %>%
    mutate(reference = s, .before = 1)
  
  ecoli_rna_seq_defense_growth_medcorr = rbind(ecoli_rna_seq_defense_growth_medcorr, tmp_medcorr_tbl)
  ecoli_rna_seq_defense_growth_control = rbind(ecoli_rna_seq_defense_growth_control, tmp_medcorr_control_tbl)
}

ecoli_rna_seq_defense_growth_medcorr %>%
  ggplot() +
  geom_violin(aes(x = corr, y = marker), color = "grey80", fill = "grey80", alpha = .2, data = ecoli_rna_seq_defense_growth_control) +
  geom_violin(aes(x = corr, y = marker), fill = NA) +
  geom_jitter(aes(x = corr, y = marker), height = 0.2, width = 0) +
  xlim(-1, 1) +
  theme_minimal()

ecoli_rna_seq_defense_growth_medcorr %>%
  filter(marker != "oriC") %>%
  ggplot() +
  geom_violin(aes(x = corr, y = marker), color = "grey80", fill = "grey80", alpha = .2, data = ecoli_rna_seq_defense_growth_control %>% filter(marker != "oriC")) +
  geom_violin(aes(x = corr, y = marker), fill = NA) +
  geom_jitter(aes(x = corr, y = marker), height = 0.2, width = 0, size = 0.5, color = "grey40") +
  geom_point(aes(x = corr, y = marker), size = 1, color = "red", data = ecoli_rna_seq_defense_growth_medcorr %>% filter(defense_system == "IAI46-contig_1_Mokosh_TypeII_7" & marker == "growth_markers")) +
  xlim(-1, 1) +
  xlab("Correlation to growth markers") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3i-growth-summary.pdf", height = 25, width = 40, unit = "mm")  

wilcox.test(ecoli_rna_seq_defense_growth_control$corr, ecoli_rna_seq_defense_growth_medcorr$corr)
wilcox.test(ecoli_rna_seq_defense_growth_control %>% filter(reference == "ECOR-44") %>% pull(corr), ecoli_rna_seq_defense_growth_medcorr %>% filter(reference == "ECOR-44") %>% pull(corr))
wilcox.test(ecoli_rna_seq_defense_growth_control %>% filter(reference != "ECOR-44") %>% pull(corr), ecoli_rna_seq_defense_growth_medcorr %>% filter(reference != "ECOR-44") %>% pull(corr))

explore_correlations_defense_to_genes("IAI46-contig_1_Mokosh_TypeII_7", ecoli_annotations %>% filter(Gene %in% growth_markers_up) %>% pull(Geneid) %>% unique) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ylab("Growth markers") +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p.adjust("3.99103187173683e-09", n = ecoli_defenses %>% pull(defense_system) %>% unique() %>% length)
round(5.627355, digits = 2)

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3i-growth-example.pdf", height = 40, width = 40, unit = "mm")  

# Check false positives of QS?
explore_correlations_defense_to_genes("NILS04-contig_1_Mokosh_Type_I_A_7", ecoli_annotations %>% filter(Gene %in% growth_markers_up) %>% pull(Geneid) %>% unique) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ylab("Quorum sensing / Growth markers") +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())
