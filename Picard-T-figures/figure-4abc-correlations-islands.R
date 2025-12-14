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
curated_strain_assignment = googlesheets4::read_sheet(ss = "1HlRD11rCVbQhV9oSYrdiOrGbQCxC6uliqP1EHIERvlo", sheet = "Curated pangenome clustering") %>% select(run_accession, reference = cluster_strain, qc_level)

ecoli_mge_annotations = googlesheets4::read_sheet(ss = "1GcYLZgxK6yh4ogQWaq1KlHZ4RKP5-CURbXft8M1M4VQ", sheet = "Contig overview") %>% dplyr::rename(reference = strain, Chr = contig)
ecoli_curated_islands = googlesheets4::read_sheet(ss = "1I9_On3kbqvMyo2RMmi2Gg1i2X5_xqIA4t9g96xmRmyg", sheet = "E. coli") %>%
  mutate(island_name = ifelse(!is.na(subisland), paste0(island_name, '-', subisland), island_name))

ecoli_curated_islands %>% filter(bona_fide) %>% select(reference, island_name) %>% unique() %>% group_by(reference) %>% summarize(n = n()) %>% pull(n) %>% sum()

ecoli_defenses = get_ecoli_defense()
ecoli_annotations = get_bakta_annotations_from_gff()
ecoli_defense_annotations = get_ecoli_defense_annotation()

# Process the RNA-seq data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

# Compute defense-defense correlations -----

# loop over strains
ecoli_defense_correlations = NULL
ecoli_defense_to_all_correlations = NULL
ecoli_all_correlations = NULL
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
  
  tmp_spread_control = tmp_input_full %>%
    spread(key = Geneid, value = clr)
  
  tmp_matrix_def = tmp_spread_def %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_def) = tmp_spread_def %>% pull(run_accession)
  
  tmp_matrix_control = tmp_spread_control %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_matrix_control) = tmp_spread_control %>% pull(run_accession)
  
  # Compute corr between ds
  tmp_def_corr = WGCNA::cor(tmp_matrix_def)
  tmp_def_corr_reduced = tmp_def_corr
  tmp_def_corr_reduced[upper.tri(tmp_def_corr_reduced, diag = T)] = NA
  tmp_def_corr_reduced_tbl = as_tibble(tmp_def_corr_reduced) %>% 
    mutate(defense_system_1 = row.names(tmp_def_corr_reduced), .before = 1) %>% 
    gather(key = defense_system_2, value = corr, -defense_system_1) %>%
    filter(!is.na(corr)) %>% 
    mutate(reference = s, .before = 1)
  
  # Compute corr df to all
  tmp_medcorr_control = WGCNA::cor(tmp_matrix_def, tmp_matrix_control)
  tmp_medcorr_control_tbl = as_tibble(tmp_medcorr_control) %>% 
    mutate(defense_system = row.names(tmp_def_corr), .before = 1) %>% 
    gather(key = Geneid, value = corr, -defense_system) %>% 
    mutate(reference = s, .before = 1)
  
  # Compute corr all to all
  tmp_all_corr = WGCNA::cor(tmp_matrix_control)
  tmp_all_corr_reduced = tmp_all_corr
  tmp_all_corr_reduced[upper.tri(tmp_all_corr_reduced, diag = T)] = NA
  tmp_all_corr_reduced_tbl = as_tibble(tmp_all_corr_reduced) %>% 
    mutate(gene_1 = row.names(tmp_all_corr_reduced), .before = 1) %>% 
    gather(key = gene_2, value = corr, -gene_1) %>%
    filter(!is.na(corr)) %>% 
    mutate(reference = s, .before = 1)
  
  ecoli_defense_correlations = rbind(ecoli_defense_correlations, tmp_def_corr_reduced_tbl)
  ecoli_defense_to_all_correlations = rbind(ecoli_defense_to_all_correlations, tmp_medcorr_control_tbl)
  ecoli_all_correlations = rbind(ecoli_all_correlations, tmp_all_corr_reduced_tbl)
}

# Explore defense island correlations -----

ecoli_defense_correlations_w_islands = ecoli_defense_correlations %>% 
  left_join(ecoli_curated_islands %>% filter(bona_fide & !is.na(defense_system)) %>% select(defense_system_1 = defense_system, defense_island_1 = island_name, note_1 = note) %>% unique) %>%
  left_join(ecoli_curated_islands %>% filter(bona_fide & !is.na(defense_system)) %>% select(defense_system_2 = defense_system, defense_island_2 = island_name, note_2 = note) %>% unique) %>%
  mutate(localization = case_when(defense_island_1 == defense_island_2 ~ "Same island", .default = "Different islands"))

ecoli_defense_correlations_w_islands %>%
  mutate(split = reference != "ECOR-44") %>%
  filter(reference != "ECOR-44") %>%
  ggplot() +
  geom_boxplot(aes(x = abs(corr), y = localization), outlier.shape = NA) +
  geom_jitter(aes(x = abs(corr), y = localization), height = 0.2, size = 0.5, data = ecoli_defense_correlations_w_islands %>% filter(reference != "ECOR-44" & localization == "Same island")) +
  xlim(0, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

wilcox.test(ecoli_defense_correlations_w_islands %>% filter(reference != "ECOR-44" & localization == "Same island") %>% pull(corr) %>% abs(.),
            ecoli_defense_correlations_w_islands %>% filter(reference != "ECOR-44" & localization == "Different islands") %>% pull(corr) %>% abs(.))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-ecoli-islands-corr-v2.pdf", height = 40, width = 60, unit = "mm")  

# Candidate regulators -----

left_join(
  ecoli_curated_islands %>% filter(bona_fide) %>% select(reference, island_name) %>% unique,
  ecoli_curated_islands %>% filter(note == "candidate_regulator") %>% select(reference, island_name, note) %>% unique
) %>%
  mutate(regulator = ifelse(!is.na(note), "Putative regulator identified", "No putative regulator identified")) %>%
  pull(regulator) %>% table

ecoli_defense_to_regulators = ecoli_defense_to_all_correlations %>%
  left_join(ecoli_curated_islands %>% filter(bona_fide & !is.na(defense_system)) %>% select(defense_system, defense_island_1 = island_name, note_1 = note) %>% unique) %>%
  left_join(ecoli_curated_islands %>% filter(note == "candidate_regulator") %>% select(Geneid, defense_island_2 = island_name, bona_fide)) %>%
  filter(defense_island_1 == defense_island_2)

ecoli_defense_to_regulators_identification = ecoli_defense_to_regulators %>%
  group_by(defense_island_1, Geneid) %>%
  summarize(med_abs_corr = median(abs(corr))) %>%
  filter(med_abs_corr == max(med_abs_corr)) %>%
  ungroup() %>%
  filter(med_abs_corr > 0.3)

ecoli_regulator_to_defense = ecoli_defense_to_regulators %>%
  filter(Geneid %in% ecoli_defense_to_regulators_identification$Geneid) %>%
  mutate(type = "regulator vs island")

ecoli_regulator_to_nearby_correlations_unfilt =
  ecoli_defense_to_regulators_identification %>%
  dplyr::rename(regulator = Geneid) %>%
  left_join(rbind(ecoli_all_correlations %>% filter(gene_1 %in% ecoli_defense_to_regulators_identification$Geneid) %>% dplyr::rename(regulator = gene_1, Geneid = gene_2),
                  ecoli_all_correlations %>% filter(gene_2 %in% ecoli_defense_to_regulators_identification$Geneid) %>% dplyr::rename(regulator = gene_2, Geneid = gene_1)))

ecoli_regulator_to_nearby_correlations = ecoli_regulator_to_nearby_correlations_unfilt %>%
  left_join(ecoli_curated_islands %>% select(regulator = Geneid, regulator_bona_fide = bona_fide, regulator_island = island_name, regulator_position = gene_type, regulator_note = note) %>% unique) %>%
  left_join(ecoli_curated_islands %>% select(Geneid, target_bona_fide = bona_fide, target_df = defense_system, target_island = island_name, target_position = gene_type, target_note = note) %>% unique) %>%
  filter(regulator_island == target_island & is.na(target_bona_fide) & is.na(target_df)) %>%
  filter(regulator_bona_fide | regulator_position == target_position) %>%
  mutate(type = "regulator vs nearby")

ecoli_regulator_to_all_correlations = ecoli_all_correlations %>%
  filter(gene_1 %in% ecoli_defense_to_regulators_identification$Geneid | gene_2 %in% ecoli_defense_to_regulators_identification$Geneid) %>%
  mutate(regulator = ifelse(gene_1 %in% ecoli_defense_to_regulators_identification$Geneid, gene_1, gene_2)) %>%
  mutate(type = "regulator vs all")

ecoli_defense_to_regulators_w_controls = rbind(
  ecoli_regulator_to_defense %>% select(reference, corr, regulator = Geneid, type) %>% mutate(abs_corr = abs(corr), dir = sign(corr)) %>% select(-corr),
  #ecoli_regulator_to_defense %>% dplyr::rename(regulator = Geneid) %>% group_by(reference, type, regulator) %>% summarize(abs_corr = median(abs(corr))),
  ecoli_regulator_to_nearby_correlations %>% group_by(reference, type, regulator) %>% summarize(abs_corr = median(abs(corr)), dir = sign(median(corr))),
  ecoli_regulator_to_all_correlations %>% group_by(reference, type, regulator) %>% summarize(abs_corr = median(abs(corr)), dir = sign(median(corr)))) %>%
  mutate(type = factor(type, levels = rev(c("regulator vs island", "regulator vs nearby" , "regulator vs all"))))

table(ecoli_defense_to_regulators_w_controls$type)

ecoli_defense_to_regulators_w_controls %>%
  mutate(dir = as.character(dir)) %>%
  ggplot() +
  geom_jitter(aes(x = abs_corr, y = type, color = dir), height = 0.1, width = 0, size = 0.5) +
  geom_boxplot(aes(x = abs_corr, y = type), colour = "grey30", fill = NA, width = 0.2, outliers = F) +
  xlim(0, 1) +
  xlab("Correlation coefficient") +
  scale_color_manual(values = c("1" = "#619EBD", "-1" = "#CA8258")) +
  # theme_minimal() +
  # theme(legend.position = "none",
  #       axis.title.y = element_blank(),
  #       text = element_text(size = 6),
  #       panel.grid.minor = element_blank(),
  #       panel.grid.major.y = element_blank()) +
  theme_void() +
  theme(legend.position = "none",
        panel.grid.major.x = element_line())

wilcox.test(ecoli_defense_to_regulators_w_controls %>% filter(type == "regulator vs island") %>% pull(abs_corr),
            ecoli_defense_to_regulators_w_controls %>% filter(type == "regulator vs all") %>% pull(abs_corr))

wilcox.test(ecoli_defense_to_regulators_w_controls %>% filter(type == "regulator vs island") %>% pull(abs_corr),
            ecoli_defense_to_regulators_w_controls %>% filter(type == "regulator vs nearby") %>% pull(abs_corr))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-ecoli-islands-regulators.pdf", height = 27.8, width = 21.5, unit = "mm")  

ecoli_defense_to_regulators %>%
  group_by(defense_island_2, Geneid) %>%
  summarize(mean = mean(abs(corr)),
            sd = sd(abs(corr))) %>%
  View()

# Let's focus on one example: NILS44-contig_1-cantidate_island_1

genes_from_island_of_interest = ecoli_curated_islands %>% 
  filter(island_name == "NILS44-contig_1-cantidate_island_1") %>% 
  mutate(gene_index = as.numeric(gsub(".*_", "", Geneid))) %>%
  filter(gene_index >= 1508 & gene_index <= 1521) %>%
  pull(Geneid)

p_corr = ecoli_all_correlations %>% 
  filter(gene_1 %in% genes_from_island_of_interest & gene_2 %in% genes_from_island_of_interest) %>%
  ggplot() +
  geom_tile(aes(x = gene_1, y = gene_2, fill = corr)) +
  geom_text(aes(x = gene_1, y = gene_2, label = round(corr, digits = 2)), size = 2) +
  scico::scale_fill_scico(palette = "vik", begin = 0.2, end = 0.8, limits = c(-1 , 1)) +
  theme_minimal() +
  coord_fixed() +
  theme(axis.text.x = element_text(angle = 90),
        axis.title = element_blank(),
        panel.grid.major = element_blank(),
        text = element_text(size = 6))

p_genes = ecoli_curated_islands %>%
  filter(island_name == "NILS44-contig_1-cantidate_island_1") %>%
  filter(Geneid %in% genes_from_island_of_interest) %>%
  left_join(ecoli_defense_annotations) %>%
  mutate(label = case_when(
    note == "candidate_regulator" ~ "regulator",
    !is.na(defense_annotation) ~ defense_annotation,
    .default = Gene)) %>%
  select(Chr, Geneid, Start, End, Strand, label, defense_system) %>%
  unique() %>%
  ggplot(aes(xmin = Start, xmax = End, y = Chr, forward = c("+" = T, "-" = F)[Strand], label = label, fill = defense_system)) +
  geom_gene_arrow() +
  scale_fill_manual(values = c("#3F637F", "#899563"), na.value = "grey50") +
  geom_gene_label(color = "white", size = 4) +
  theme_genes() +
  theme(legend.position = "none")

p_corr / p_genes + plot_layout(widths = c(0.8 , 0.2))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-ecoli-island-regulator-example.pdf", height = 200, width = 250, unit = "mm")  

ecoli_curated_islands %>%
  filter(Geneid %in% genes_from_island_of_interest & !is.na(defense_system)) %>%
  left_join(ecoli_rna_seq_normalised) %>%
  group_by(defense_system, run_accession) %>%
  summarize(med_clr = median(clr)) %>%
  ungroup() %>%
  get_sample_metadata() %>%
  filter(medium == "LB pH 5,25") %>%
  ggplot() +
  geom_boxplot(aes(x = defense_system, med_clr, color = growth), outliers = F) +
  geom_jitter(aes(x = defense_system, med_clr, color = growth), width = 0.2, height = 0, size = 0.5) +
  scale_color_manual(values = c("Expo" = "#FAA588", "ON" = "#185460")) +
  ylab("CLRs") +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.title.x = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-ecoli-island-regulator-example-inset.pdf", height = 30, width = 30, unit = "mm")  
