# The goal of this script is to generate the imodulons plot for figure 1

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

sp_names = c(
  "streptomyces" = "Streptomyces albidoflavus",
  "paeruginosa" = "Pseudomonas aeruginosa",
  "salmonella" = "Salmonella enterica",
  "acinetobacter" = "Acinetobacter baumannii",
  "psyringae" = "Pseudomonas syringae",
  "bacillus" = "Bacillus subtilis",
  "vibrio" = "Vibrio natriegens",
  "pputida" = "Pseudomonas putida",
  "mycobacterium" = "Mycobacterium tuberculosis",
  "ecoli" = "Escherichia coli",
  "staph" = "Staphylococcus aureus",
  "synechococcus" = "Synechococcus elongatus",
  "sulfolobus" = "Sulfolobus acidocaldarius",
  "streptococcus" = "Streptococcus pyogenes"
)

imodulons_mge_annotations = googlesheets4::read_sheet(ss = "1tgX7r34FW78dVbhew2o64T5nwJEhWs656QdnqZwPIlQ", sheet = "Contig overview") %>% dplyr::rename(reference = strain, Chr = contig)
imodulons_curated_islands = googlesheets4::read_sheet(ss = "1I9_On3kbqvMyo2RMmi2Gg1i2X5_xqIA4t9g96xmRmyg", sheet = "iModulons")

imodulons_defenses = get_imodulons_defense()
imodulons_annotations = get_imodulons_annotations_from_gff() %>% mutate(Geneid = gsub("^[^-]+-", "", Geneid))
imodulons_defense_annotations = get_imodulons_defense_annotation()

# Load data -----

imodulons_expression_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-EXPRESSION.tsv.gz")
imodulons_defenses_metadata = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-DEFENSES-SUMMARY.tsv.gz")
imodulons_gff_summary = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-GFFs.tsv.gz")
imodulons_curated_islands = imodulons_curated_islands %>% left_join(imodulons_gff_summary %>% select(Geneid = protein, im_gene_id))

# Compute correlations =====

# loop over species
imodulons_defense_correlations = NULL
imodulons_defense_to_all_correlations = NULL
imodulons_all_correlations = NULL
for (s in names(sp_names)){
  # prepare data
  tmp_input_full = imodulons_expression_normalised %>%
    filter(reference == s) %>%
    select(im_gene_id, run_accession, clr)
  
  tmp_spread_def = tmp_input_full %>%
    filter(im_gene_id %in% (imodulons_defenses_metadata %>% pull(im_gene_id))) %>%
    left_join(imodulons_defenses_metadata %>% select(im_gene_id, defense_system)) %>%
    group_by(run_accession, defense_system) %>%
    summarize(clr = median(clr)) %>%
    ungroup() %>%
    spread(key = defense_system, value = clr)
  
  tmp_spread_control = tmp_input_full %>%
    spread(key = im_gene_id, value = clr)
  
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
    gather(key = im_gene_id, value = corr, -defense_system) %>% 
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
  
  imodulons_defense_correlations = rbind(imodulons_defense_correlations, tmp_def_corr_reduced_tbl)
  imodulons_defense_to_all_correlations = rbind(imodulons_defense_to_all_correlations, tmp_medcorr_control_tbl)
  imodulons_all_correlations = rbind(imodulons_all_correlations, tmp_all_corr_reduced_tbl)
}

# System-system correlations =====

curated_islands_for_join = imodulons_curated_islands %>% 
  filter(bona_fide & !is.na(defense_system)) %>% 
  group_by(reference, Chr, defense_system, island_name) %>%
  summarize(position = round(mean(min(c(Start, End)), max(c(Start, End))) / 10**3)) %>%
  ungroup() %>%
  dplyr::rename(species = reference, seqid = Chr, df = defense_system) %>%
  mutate(df = gsub(".*ordered_|_[^_]+$", "", df))

defense_correlation_summary_w_islands = imodulons_defense_correlations %>%
  mutate(df1 = gsub(".*ordered_|_[^_]+$", "", defense_system_1),
         df2 = gsub(".*ordered_|_[^_]+$", "", defense_system_2)) %>%
  left_join(curated_islands_for_join %>% dplyr::rename(df1 = df, defense_island_1 = island_name, position1 = position)) %>%
  left_join(curated_islands_for_join %>% dplyr::rename(df2 = df, defense_island_2 = island_name)) %>% 
  mutate(localization = case_when(defense_island_1 == defense_island_2 ~ "Same island", .default = "Different islands"))

defense_correlation_summary_w_islands %>%
  ggplot() +
  geom_boxplot(aes(x = abs(corr), y = localization), outlier.shape = NA) +
  geom_jitter(aes(x = abs(corr), y = localization), height = 0.2, size = 0.5, data = defense_correlation_summary_w_islands %>% filter(localization == "Same island")) +
  xlim(0, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

wilcox.test(defense_correlation_summary_w_islands %>% filter(localization == "Same island") %>% pull(corr) %>% abs(.),
            defense_correlation_summary_w_islands %>% filter(localization == "Different islands") %>% pull(corr) %>% abs(.))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-imodulons-islands-corr.pdf", height = 40, width = 60, unit = "mm")  

# Candidate regulators -----

left_join(
  imodulons_curated_islands %>% filter(bona_fide) %>% select(reference, island_name) %>% unique,
  imodulons_curated_islands %>% filter(note == "candidate_regulator") %>% select(reference, island_name, note) %>% unique
) %>%
  mutate(regulator = ifelse(!is.na(note), "Putative regulator identified", "No putative regulator identified")) %>%
  pull(regulator) %>% table

imodulons_defense_to_regulators = imodulons_defense_to_all_correlations %>%
  left_join(imodulons_curated_islands %>% filter(bona_fide & !is.na(defense_system)) %>% select(defense_system, defense_island_1 = island_name, note_1 = note) %>% unique) %>%
  left_join(imodulons_curated_islands %>% filter(note == "candidate_regulator") %>% select(im_gene_id, defense_island_2 = island_name, bona_fide)) %>%
  filter(defense_island_1 == defense_island_2)

imodulons_defense_to_regulators_identification = imodulons_defense_to_regulators %>%
  group_by(defense_island_1, im_gene_id) %>%
  summarize(med_abs_corr = median(abs(corr))) %>%
  filter(med_abs_corr == max(med_abs_corr)) %>%
  ungroup()

imodulons_regulator_to_defense = imodulons_defense_to_regulators %>%
  filter(im_gene_id %in% imodulons_defense_to_regulators_identification$im_gene_id) %>%
  mutate(type = "regulator vs island")

imodulons_regulator_to_nearby_correlations_unfilt =
  imodulons_defense_to_regulators_identification %>%
  dplyr::rename(regulator = im_gene_id) %>%
  left_join(rbind(imodulons_all_correlations %>% filter(gene_1 %in% imodulons_defense_to_regulators_identification$im_gene_id) %>% dplyr::rename(regulator = gene_1, im_gene_id = gene_2),
                  imodulons_all_correlations %>% filter(gene_2 %in% imodulons_defense_to_regulators_identification$im_gene_id) %>% dplyr::rename(regulator = gene_2, im_gene_id = gene_1)))

imodulons_regulator_to_nearby_correlations = imodulons_regulator_to_nearby_correlations_unfilt %>%
  left_join(imodulons_curated_islands %>% select(regulator = im_gene_id, regulator_bona_fide = bona_fide, regulator_island = island_name, regulator_position = gene_type, regulator_note = note) %>% unique) %>%
  left_join(imodulons_curated_islands %>% select(im_gene_id, target_bona_fide = bona_fide, target_df = defense_system, target_island = island_name, target_position = gene_type, target_note = note) %>% unique) %>%
  filter(regulator_island == target_island & is.na(target_bona_fide) & is.na(target_df)) %>%
  filter(regulator_bona_fide | regulator_position == target_position) %>%
  mutate(type = "regulator vs nearby")

imodulons_regulator_to_all_correlations = imodulons_all_correlations %>%
  filter(gene_1 %in% imodulons_defense_to_regulators_identification$im_gene_id | gene_2 %in% imodulons_defense_to_regulators_identification$im_gene_id) %>%
  mutate(regulator = ifelse(gene_1 %in% imodulons_defense_to_regulators_identification$im_gene_id, gene_1, gene_2)) %>%
  mutate(type = "regulator vs all")

imodulons_defense_to_regulators_w_controls = rbind(
  imodulons_regulator_to_defense %>% select(reference, corr, regulator = im_gene_id, type) %>% mutate(abs_corr = abs(corr), dir = sign(corr)) %>% select(-corr),
  #imodulons_regulator_to_defense %>% dplyr::rename(regulator = im_gene_id) %>% group_by(reference, type, regulator) %>% summarize(abs_corr = median(abs(corr))),
  imodulons_regulator_to_nearby_correlations %>% group_by(reference, type, regulator) %>% summarize(abs_corr = median(abs(corr)), dir = sign(median(corr))),
  imodulons_regulator_to_all_correlations %>% group_by(reference, type, regulator) %>% summarize(abs_corr = median(abs(corr)), dir = sign(median(corr)))) %>%
  mutate(type = factor(type, levels = rev(c("regulator vs island", "regulator vs nearby" , "regulator vs all"))))

# Super sparse
table(imodulons_defense_to_regulators_w_controls$type)

imodulons_defense_to_regulators_w_controls %>%
  mutate(dir = as.character(dir)) %>%
  ggplot() +
  geom_jitter(aes(x = abs_corr, y = type, color = dir), height = 0.1, width = 0, size = 0.5) +
  geom_boxplot(aes(x = abs_corr, y = type), colour = "grey30", fill = NA, width = 0.2, outliers = F) +
  xlim(0, 1) +
  xlab("Correlation coefficient") +
  scale_color_manual(values = c("-1" = "#619EBD", "1" = "#CA8258")) +
  # theme_minimal() +
  # theme(legend.position = "none",
  #       axis.title.y = element_blank(),
  #       text = element_text(size = 6),
  #       panel.grid.minor = element_blank(),
  #       panel.grid.major.y = element_blank()) +
  theme_void() +
  theme(legend.position = "none",
        panel.grid.major.x = element_line())

wilcox.test(imodulons_defense_to_regulators_w_controls %>% filter(type == "regulator vs island") %>% pull(abs_corr),
            imodulons_defense_to_regulators_w_controls %>% filter(type == "regulator vs all") %>% pull(abs_corr))

wilcox.test(imodulons_defense_to_regulators_w_controls %>% filter(type == "regulator vs island") %>% pull(abs_corr),
            imodulons_defense_to_regulators_w_controls %>% filter(type == "regulator vs nearby") %>% pull(abs_corr))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-imodulons-islands-regulators.pdf", height = 27.8, width = 21.5, unit = "mm")  
