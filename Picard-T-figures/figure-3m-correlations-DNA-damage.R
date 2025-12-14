# The goal of this script is to look at the medcorr between defense and SOS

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

damage_markers <- c(
  "recA", "lexA",
  "uvrA", "uvrB", "uvrD",
  "umuD", "umuC",
  "dinB",
  "sulA",
  "ssb",
  "recN",
  "ruvA", "ruvB",
  "yebG", "ydjQ", "ydjM", "yjiW", "yjiX",
  "tisAB", "symE",
  "cho",
  "polB"
)

# Process the input data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

ecoli_rna_seq_normalised_annotated = ecoli_rna_seq_normalised %>%
  left_join(ecoli_annotations) %>%
  left_join(ecoli_defenses)

# Explore defense-damage medcorr taking the medcorr of median gene sets -----

# loop over strains
ecoli_rna_seq_defense_damage_medcorr = NULL
ecoli_rna_seq_defense_damage_control = NULL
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
  
  tmp_spread_damage = tmp_input_full %>%
    left_join(ecoli_annotations) %>%
    filter(Gene %in% damage_markers) %>%
    dplyr::rename(marker = Gene) %>%
    group_by(run_accession, marker) %>%
    summarize(clr = median(clr)) %>%
    ungroup() %>%
    spread(key = marker, value = clr)
  
  tmp_spread_control = tmp_input_full %>%
    spread(key = Geneid, value = clr)
  
  tmp_matrix_def = tmp_spread_def %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_def) = tmp_spread_def %>% pull(run_accession)
  
  tmp_matrix_damage = tmp_spread_damage %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_damage) = tmp_spread_damage %>% pull(run_accession)
  
  tmp_matrix_control = tmp_spread_control %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_control) = tmp_spread_control %>% pull(run_accession)
  
  # Compute corr
  tmp_medcorr = WGCNA::cor(tmp_matrix_damage, tmp_matrix_def)
  tmp_medcorr_tbl = as_tibble(tmp_medcorr) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(reference = s, .before = 1)
  
  tmp_medcorr_control = WGCNA::cor(tmp_matrix_damage, tmp_matrix_control)
  tmp_medcorr_control_tbl = as_tibble(tmp_medcorr_control) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(defense_system = "control") %>%
    mutate(reference = s, .before = 1)
  
  ecoli_rna_seq_defense_damage_medcorr = rbind(ecoli_rna_seq_defense_damage_medcorr, tmp_medcorr_tbl)
  ecoli_rna_seq_defense_damage_control = rbind(ecoli_rna_seq_defense_damage_control, tmp_medcorr_control_tbl)
}

ecoli_rna_seq_defense_damage_medcorr %>%
  ggplot() +
  geom_boxplot(aes(x = corr, y = fct_reorder(marker, corr, median)), outliers = F) +
  xlab("Correlation to SOS") +
  xlim(-1, 1) +
  facet_wrap(~reference) +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("~/Downloads/SOS-tmp-plot.pdf", width = 90, height = 70, units = "mm")

ecoli_rna_seq_defense_damage_medcorr %>%
  group_by(marker) %>%
  summarize(medcorr = median(corr),
            refs = paste0(unique(reference), collapse = ';')) %>%
  View()

wilcox.test(ecoli_rna_seq_defense_damage_control$corr, ecoli_rna_seq_defense_damage_medcorr %>% filter(marker == "recA") %>% pull(corr))
wilcox.test(ecoli_rna_seq_defense_damage_control$corr, ecoli_rna_seq_defense_damage_medcorr$corr)

ecoli_rna_seq_defense_damage_medcorr %>% View()

ecoli_rna_seq_defense_damage_medcorr %>% 
  filter(marker == "recA") %>% View()
  ggplot() +
  geom_violin(aes(x = corr, y = marker), color = "grey85", fill = "grey85", alpha = .2, data =  ecoli_rna_seq_defense_damage_control %>% filter(marker == "recA")) +
  geom_violin(aes(x = corr, y = marker), color = "grey40", fill = NA) +
  geom_jitter(aes(x = corr, y = marker), height = 0.4, width = 0, size = 0.5, color = "grey40") +
  geom_point(aes(x = corr, y = marker), size = 1, color = "red", data = ecoli_rna_seq_defense_damage_medcorr %>% filter(marker == "recA" & defense_system == "BDX03-contig_5_Druantia_III_2")) +
  xlim(-1, 1) +
  xlab("Correlation to recA") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3i-damage-summary.pdf", height = 25, width = 40, unit = "mm")  

explore_correlations_defense_to_genes("BDX03-contig_5_Druantia_III_2", ecoli_rna_seq_normalised_annotated %>% filter(Gene == "recA") %>% pull(Geneid) %>% unique) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ylab("Transposases expression") +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p.adjust("3.30000706337498e-06", n = nrow(ecoli_rna_seq_defense_damage_medcorr %>% filter(marker == "recA")))
round(4.65301, digits = 2)*10**-4

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3i-damage-example.pdf", height = 40, width = 40, unit = "mm")  

# Expression levels of SOS response across strains? -----

ecoli_rna_seq_normalised_annotated %>%
  filter(Gene %in% damage_markers) %>%
  ggplot() +
  geom_boxplot(aes(x = clr, y = fct_reorder(Gene, clr, median)), outliers = F) +
  xlab("CLR of SOS") +
  facet_wrap(~reference) +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())
