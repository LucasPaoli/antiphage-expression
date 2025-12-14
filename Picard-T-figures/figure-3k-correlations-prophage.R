# The goal of this script is to look at the medcorr between defense and prophages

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

prophages_genes = get_prophage_genes()

# Read & process the input data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

assertthat::assert_that(!any(ecoli_rna_seq_normalised %>% select(reference, run_accession) %>% unique %>% mutate(d = duplicated(run_accession)) %>% pull(d)))

ecoli_rna_seq_normalised_annotated = ecoli_rna_seq_normalised %>%
  left_join(ecoli_annotations) %>%
  left_join(ecoli_defenses)

prophages_structural_expression = prophages_genes %>% 
  filter(grepl("[T|t]ail|[H|h]ead|[C|c]apsid", annotation_description) | grepl("[T|t]ail|[H|h]ead|[C|c]apsid", Product)) %>%
  select(reference, prophage, Geneid) %>%
  left_join(ecoli_rna_seq_normalised %>% select(Geneid, clr, run_accession)) %>%
  group_by(reference, run_accession, prophage) %>%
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

# Explore defense-prophage corr taking the medcorr of median gene sets -----

# loop over strains
ecoli_rna_seq_defense_prophage_medcorr = NULL
ecoli_rna_seq_defense_prophage_control = NULL
for (s in strains_dict){
  # prepare data
  tmp_input_full = ecoli_rna_seq_normalised %>%
    filter(reference == s) %>%
    select(Geneid, run_accession, clr)
  
  tmp_spread_def = defense_sys_expression %>%
    filter(reference == s) %>%
    spread(key = defense_system, value = clr)
  
  tmp_spread_prophage = prophages_structural_expression %>%
    filter(reference == s) %>%
    spread(key = prophage, value = clr)
  
  if (nrow(tmp_spread_prophage) == 0) next
  
  tmp_spread_control = tmp_input_full %>%
    spread(key = Geneid, value = clr)
  
  tmp_matrix_def = tmp_spread_def %>% select(-run_accession, -reference) %>% as.matrix()
  row.names(tmp_matrix_def) = tmp_spread_def %>% pull(run_accession)
  
  tmp_matrix_prophage = tmp_spread_prophage %>% select(-run_accession, -reference) %>% as.matrix()
  row.names(tmp_matrix_prophage) = tmp_spread_prophage %>% pull(run_accession)
  
  tmp_matrix_control = tmp_spread_control %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_control) = tmp_spread_control %>% pull(run_accession)
  
  assertthat::assert_that(all(row.names(tmp_matrix_prophage) == row.names(tmp_matrix_def)))
  assertthat::assert_that(all(row.names(tmp_matrix_prophage) == row.names(tmp_matrix_control)))
  
  # Compute corr
  tmp_medcorr = WGCNA::cor(tmp_matrix_prophage, tmp_matrix_def)
  tmp_medcorr_tbl = as_tibble(tmp_medcorr) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(reference = s, .before = 1)
  
  tmp_medcorr_control = WGCNA::cor(tmp_matrix_prophage, tmp_matrix_control)
  tmp_medcorr_control_tbl = as_tibble(tmp_medcorr_control) %>% 
    mutate(marker = row.names(tmp_medcorr), .before = 1) %>% 
    gather(key = defense_system, value = corr, -marker) %>% 
    mutate(defense_system = "control") %>%
    mutate(reference = s, .before = 1)
  
  ecoli_rna_seq_defense_prophage_medcorr = rbind(ecoli_rna_seq_defense_prophage_medcorr, tmp_medcorr_tbl)
  ecoli_rna_seq_defense_prophage_control = rbind(ecoli_rna_seq_defense_prophage_control, tmp_medcorr_control_tbl)
}

# Summary plot =====

ecoli_rna_seq_defense_prophage_medcorr %>%
  ggplot() +
  geom_violin(aes(x = corr, y = "Prophages"), color = "grey85", fill = "grey85", alpha = .2, data = ecoli_rna_seq_defense_prophage_control) +
  geom_violin(aes(x = corr, y = "Prophages"), color = "grey40", fill = NA) +
  geom_jitter(aes(x = corr, y = "Prophages"), height = 0.4, width = 0, size = 0.5, color = "grey40") +
  geom_point(aes(x = corr, y = "Prophages"), size = 1, color = "red", data = ecoli_rna_seq_defense_prophage_medcorr %>% filter(defense_system == "ECOR-46-contig_2_BREX_I_3" & marker == "contig_2|provirus_3671432_3707551")) +
  xlim(-1, 1) +
  xlab("Correlation to prophage") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3k-prophage-summary.pdf", height = 25, width = 40, unit = "mm")  

wilcox.test(ecoli_rna_seq_defense_prophage_control$corr, ecoli_rna_seq_defense_prophage_medcorr$corr)
wilcox.test(ecoli_rna_seq_defense_prophage_control %>% filter(reference == "ECOR-44") %>% pull(corr), ecoli_rna_seq_defense_prophage_medcorr %>% filter(reference == "ECOR-44") %>% pull(corr))
wilcox.test(ecoli_rna_seq_defense_prophage_control %>% filter(reference != "ECOR-44") %>% pull(corr), ecoli_rna_seq_defense_prophage_medcorr %>% filter(reference != "ECOR-44") %>% pull(corr))


suppl_summary_1 = ecoli_rna_seq_defense_prophage_medcorr %>% 
  filter(reference == "ECOR-44") %>%
  ggplot() +
  geom_violin(aes(x = corr, y = "Prophages"), color = "grey85", fill = "grey85", alpha = .2, data = ecoli_rna_seq_defense_prophage_control %>% filter(reference == "ECOR-44")) +
  geom_violin(aes(x = corr, y = "Prophages"), color = "grey40", fill = NA) +
  geom_jitter(aes(x = corr, y = "Prophages"), height = 0.4, width = 0, size = 0.5, color = "grey40") +
  xlim(-1, 1) +
  xlab("Correlation to prophage") +
  ggtitle("ECOR-44") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

suppl_summary_2 = ecoli_rna_seq_defense_prophage_medcorr %>% 
  filter(reference != "ECOR-44") %>%
  ggplot() +
  geom_violin(aes(x = corr, y = "Prophages"), color = "grey85", fill = "grey85", alpha = .2, data = ecoli_rna_seq_defense_prophage_control %>% filter(reference != "ECOR-44")) +
  geom_violin(aes(x = corr, y = "Prophages"), color = "grey40", fill = NA) +
  geom_jitter(aes(x = corr, y = "Prophages"), height = 0.4, width = 0, size = 0.5, color = "grey40") +
  xlim(-1, 1) +
  xlab("Correlation to prophage") +
  ggtitle("Other strains") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

suppl_summary_1 | suppl_summary_2
ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-8-prophage-correlation-strains.pdf", height = 50, width = 120, unit = "mm")  

explore_correlations_defense_to_genes("ECOR-46-contig_2_BREX_I_3", prophages_genes %>% filter(prophage == "contig_2|provirus_3671432_3707551" & (grepl("[T|t]ail|[H|h]ead|[C|c]apsid", annotation_description) | grepl("[T|t]ail|[H|h]ead|[C|c]apsid", Product))) %>% pull(Geneid)) +
  geom_smooth(method = "lm", linewidth = 0.5, color = "black") +
  ylab("Prophage expression") +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p.adjust("1.38475123913091e-06", n = nrow(ecoli_rna_seq_defense_prophage_medcorr))
round(1.125803, digits = 2)*10**-3

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3k-prophage-example.pdf", height = 40, width = 40, unit = "mm")  

prophages_structural_expression %>%
  ggplot() +
  geom_density(aes(x = clr), color = "grey40", fill = NA) +
  xlab("Prophage structural expression") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  xlim(-10, 10) +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-8-prophage-expression-density.pdf", height = 40, width = 70, unit = "mm")  

prophages_structural_expression %>%
  ggplot() +
  geom_boxplot(aes(y = fct_reorder(prophage, clr), x = clr), outliers = F) +
  xlab("Prophage structural expression") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  facet_grid(reference~., scales = "free_y", space = "free_y") +
  xlim(-10, 10) +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-8-prophage-expression.pdf", height = 150, width = 120, unit = "mm")  
