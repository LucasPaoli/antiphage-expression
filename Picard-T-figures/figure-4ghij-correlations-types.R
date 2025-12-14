# The goal of this script is to look at the medcorr between gene expressions

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)
library(gggenes)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

# Curated strain assignment:
curated_strain_assignment = googlesheets4::read_sheet(ss = "1HlRD11rCVbQhV9oSYrdiOrGbQCxC6uliqP1EHIERvlo", sheet = "Curated pangenome clustering") %>% select(run_accession, reference = cluster_strain, status, qc_level)

ecoli_defenses = get_ecoli_defense()
ecoli_annotations = get_bakta_annotations_from_gff()
ecoli_defense_annotations = get_ecoli_defense_annotation()

# get identity between defense systems
ecoli_defenses %>%
  left_join(ecoli_annotations) %>%
  group_by(reference, Chr, defense_system) %>%
  summarize(start = min(Start), end = max(End)) %>%
  select(reference, Chr, start, end, defense_system) %>%
  ungroup() %>%
  write_tsv("~/Downloads/ecoli-defenses-position.tsv")

defense_identity = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/genomes/ecoli-references/ecoli-defenses-allpairs.out", col_names = c("defense_system_1", "defense_system_2", "id"))

# Process the RNA-seq data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay") & !grepl("swap", status))

ecoli_rna_seq_normalised_defense = ecoli_rna_seq_normalised %>%
  filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system, defense_type, defense_subtype)) %>%
  group_by(reference, defense_system, defense_type, defense_subtype, run_accession) %>%
  summarize(clr = median(clr)) %>%
  ungroup() %>%
  get_sample_metadata() %>%
  mutate(sample = paste0(medium, ' ', growth, ' (', replicate, ')'))

ecoli_rna_seq_normalised_defense %>%
  group_by(reference, sample) %>%
  summarize(n = length(unique(run_accession))) %>%
  View()

# Compute defense-defense correlations -----

tmp_spread_def = ecoli_rna_seq_normalised_defense %>%
  select(sample, defense_system, clr) %>%
  spread(key = defense_system, value = clr) 

tmp_matrix_def = tmp_spread_def %>% select(-sample) %>% as.matrix()
row.names(tmp_matrix_def) = tmp_spread_def %>% pull(sample)

# Compute corr between ds
tmp_def_corr_spear = WGCNA::cor(tmp_matrix_def, use = 'pairwise.complete.obs', method = "spearman")
tmp_def_corr_spear_reduced = tmp_def_corr_spear
tmp_def_corr_spear_reduced[upper.tri(tmp_def_corr_spear_reduced, diag = T)] = NA
tmp_def_corr_spear_reduced_tbl = as_tibble(tmp_def_corr_spear_reduced) %>% 
  mutate(defense_system_1 = row.names(tmp_def_corr_spear_reduced), .before = 1) %>% 
  gather(key = defense_system_2, value = spearman, -defense_system_1) %>%
  filter(!is.na(spearman)) %>%
  mutate(reference_1 = gsub("-contig.*", "", defense_system_1),
         reference_2 = gsub("-contig.*", "", defense_system_2)) %>%
  filter(reference_1 != reference_2)

# Compute corr between ds
tmp_def_corr_pearson = WGCNA::cor(tmp_matrix_def, use = 'pairwise.complete.obs', method = "pearson")
tmp_def_corr_pearson_reduced = tmp_def_corr_pearson
tmp_def_corr_pearson_reduced[upper.tri(tmp_def_corr_pearson_reduced, diag = T)] = NA
tmp_def_corr_pearson_reduced_tbl = as_tibble(tmp_def_corr_pearson_reduced) %>% 
  mutate(defense_system_1 = row.names(tmp_def_corr_pearson_reduced), .before = 1) %>% 
  gather(key = defense_system_2, value = pearson, -defense_system_1) %>%
  filter(!is.na(pearson)) %>%
  mutate(reference_1 = gsub("-contig.*", "", defense_system_1),
         reference_2 = gsub("-contig.*", "", defense_system_2)) %>%
  filter(reference_1 != reference_2)

ecoli_rna_seq_defense_correlations = tmp_def_corr_spear_reduced_tbl %>%
  left_join(tmp_def_corr_pearson_reduced_tbl) %>%
  left_join(ecoli_defenses %>% select(defense_system_1 = defense_system, defense_type_1 = defense_type, defense_subtype_1 = defense_subtype) %>% unique) %>%
  left_join(ecoli_defenses %>% select(defense_system_2 = defense_system, defense_type_2 = defense_type, defense_subtype_2 = defense_subtype) %>% unique) %>%
  left_join(rbind(defense_identity %>% select(defense_system_1, defense_system_2, id), defense_identity %>% select(defense_system_2 = defense_system_1, defense_system_1 = defense_system_2, id))) %>%
  mutate(category = case_when(
    id > 90 ~ "Similar systems",
    defense_subtype_1 == defense_subtype_2 ~ "Same subtype",
    defense_type_1 == defense_type_2 ~ "Same type",
    .default = "Different types")
  ) %>%
  mutate(category = factor(category, levels = rev(c("Similar systems", "Same subtype", "Same type", "Different types"))))

ecoli_rna_seq_defense_correlations %>%
  ggplot() +
  geom_point(aes(x = pearson, y = spearman)) + 
  theme_minimal()

# Explore defense type correlations -----

ecoli_rna_seq_defense_correlations %>%
  ggplot() +
  geom_violin(aes(x = pearson, y = category)) +
  geom_boxplot(aes(x = pearson, y = category), width = 0.2, outlier.shape = NA) +
  xlim(-1, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4g-defense-correlations-similarity.pdf", height = 60, width = 60, unit = "mm")  

pairwise.wilcox.test(ecoli_rna_seq_defense_correlations %>% pull(pearson),
                     ecoli_rna_seq_defense_correlations %>% pull(category))

ecoli_rna_seq_defense_correlations %>%
  filter(category %in% c("Similar systems", "Same subtype")) %>%
  group_by(defense_subtype_1) %>%
  mutate(n = n()) %>%
  ungroup() %>%
  filter(n > 2) %>% 
  filter(defense_subtype_1 %in% c("PsyrTA", "Mokosh_TypeII", "Lit", "Retron_I_C", "CBASS_I")) %>% #
  ggplot() +
  geom_violin(aes(x = pearson, y = fct_reorder(defense_subtype_1, pearson))) +
  geom_boxplot(aes(x = pearson, y = fct_reorder(defense_subtype_1, pearson)), width = 0.1, outlier.shape = NA) +
  xlim(-1, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4h-defense-subtype-correlations.pdf", height = 60, width = 60, unit = "mm")  


# Plot examples -----

ecoli_rna_seq_defense_correlations %>% View()

ecoli_rna_seq_defense_correlations %>% filter(defense_system_1 %in% c("NILS44-contig_1_PsyrTA_5", "ECOR-46-contig_2_PsyrTA_15") & defense_system_2 %in% c("NILS44-contig_1_PsyrTA_5", "ECOR-46-contig_2_PsyrTA_15"))
tmp_spread_def %>% select(sample, `NILS44-contig_1_PsyrTA_5`, `ECOR-46-contig_2_PsyrTA_15`) %>% View()
p_ex_1 = tmp_spread_def %>%
  ggplot(aes(x = `NILS44-contig_1_PsyrTA_5`, y = `ECOR-46-contig_2_PsyrTA_15`)) +
  geom_point(size = 0.5) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ggtitle("Correlation: 0.873, Identity: 97.4%") +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

ecoli_rna_seq_defense_correlations %>% filter(defense_system_1 %in% c("NILS44-contig_2_CBASS_I_11", "NILS04-contig_3_CBASS_I_12") & defense_system_2 %in% c("NILS44-contig_2_CBASS_I_11", "NILS04-contig_3_CBASS_I_12"))
tmp_spread_def %>% select(sample, `NILS44-contig_2_CBASS_I_11`, `NILS04-contig_3_CBASS_I_12`) %>% View()
p_ex_2 = tmp_spread_def %>%
  ggplot(aes(x = `NILS44-contig_2_CBASS_I_11`, y = `NILS04-contig_3_CBASS_I_12`)) +
  geom_point(size = 0.5) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ggtitle("Correlation: 0.0498, Identity: 99.4%") +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p_ex_1 | p_ex_2
ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4ij-defense-subtype-correlations.pdf", height = 50, width = 90, unit = "mm")  
