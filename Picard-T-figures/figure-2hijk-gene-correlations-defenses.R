# The goal of this script is to look at the correlations between defense genes 

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)
library(WGCNA)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

# Curated strain assignment:
curated_strain_assignment = googlesheets4::read_sheet(ss = "1HlRD11rCVbQhV9oSYrdiOrGbQCxC6uliqP1EHIERvlo", sheet = "Curated pangenome clustering") %>% select(run_accession, reference = cluster_strain, qc_level)

ecoli_defenses = get_ecoli_defense()
ecoli_annotations = get_bakta_annotations_from_gff() %>%
  mutate(Id = as.numeric(gsub(".*_", "", Geneid)), .after = 2)

ecoli_defenses_annotations = get_ecoli_defense_annotation() %>%
  left_join(googlesheets4::read_sheet(ss = "1JHqnP4g8I_yuONTkzQ0jlFO4784s4XT4wTp6BPqqan4", sheet = "Effectors"))

# Read & process the input data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

assertthat::assert_that(!any(ecoli_rna_seq_normalised %>% select(reference, run_accession) %>% unique %>% mutate(d = duplicated(run_accession)) %>% pull(d)))

# Explore gene-gene correlations -----

# loop over strains
ecoli_rna_seq_defense_correlations = NULL
for (s in strains_dict){
  message(paste0("Processing ", s, "..."))
  # prepare data
  tmp_input_spread = ecoli_rna_seq_normalised %>%
    filter(reference == s) %>%
    select(Geneid, run_accession, clr) %>%
    spread(key = Geneid, value = clr)
  
  tmp_input_matrix = tmp_input_spread %>% select(-run_accession) %>% as.matrix()
  row.names(tmp_input_matrix) = tmp_input_spread %>% pull(run_accession)
  
  # Compute corr
  tmp_corr = WGCNA::cor(tmp_input_matrix, use = 'pairwise.complete.obs')
  tmp_corr_reduced = tmp_corr
  tmp_corr_reduced[upper.tri(tmp_corr_reduced, diag = T)] = NA
  tmp_corr_reduced_tbl = as_tibble(tmp_corr_reduced) %>% 
    mutate(Gene1 = row.names(tmp_corr_reduced), .before = 1) %>% 
    gather(key = Gene2, value = corr, -Gene1) %>%
    filter(!is.na(corr))
  
  # Explore correlations for defense genes 
  tmp_defense_correlations = tmp_corr_reduced_tbl %>%
    filter(Gene1 %in% (ecoli_defenses %>% pull(Geneid)) & Gene2 %in% (ecoli_defenses %>% pull(Geneid))) %>%
    left_join(ecoli_defenses %>% select(Gene1 = Geneid, Defense1 = defense_system)) %>%
    left_join(ecoli_defenses %>% select(Gene2 = Geneid, Defense2 = defense_system))
  
  tmp_random_genes = tmp_corr_reduced_tbl %>% sample_n(size = 300) %>% mutate(type = "All genes")
  tmp_random_colocalized = tmp_corr_reduced_tbl %>%
    left_join(ecoli_annotations %>% select(Gene1 = Geneid, Chr1 = Chr, Id1 = Id)) %>%
    left_join(ecoli_annotations %>% select(Gene2 = Geneid, Chr2 = Chr, Id2 = Id)) %>%
    mutate(type = "Colocalized genes")
  
  tmp_random_colocalized = rbind(
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 1) %>% sample_n(size = 125) %>% select(-c(Chr1, Chr2, Id1, Id2)),
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 2) %>% sample_n(size = 60) %>% select(-c(Chr1, Chr2, Id1, Id2)),
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 3) %>% sample_n(size = 40) %>% select(-c(Chr1, Chr2, Id1, Id2)),
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 4) %>% sample_n(size = 30) %>% select(-c(Chr1, Chr2, Id1, Id2)),
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 5) %>% sample_n(size = 20) %>% select(-c(Chr1, Chr2, Id1, Id2)),
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 6) %>% sample_n(size = 15) %>% select(-c(Chr1, Chr2, Id1, Id2)),
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 7) %>% sample_n(size = 8) %>% select(-c(Chr1, Chr2, Id1, Id2)),
    tmp_random_colocalized %>% filter(Chr1 == Chr2 & abs(Id2 - Id1) <= 8) %>% sample_n(size = 1) %>% select(-c(Chr1, Chr2, Id1, Id2))
  )
  
  tmp_res = rbind(tmp_defense_correlations %>% filter(Defense1 == Defense2) %>% select(Gene1, Gene2, corr) %>% mutate(type = "Same defense system"),
                  tmp_defense_correlations %>% filter(Defense1 != Defense2) %>% select(Gene1, Gene2, corr) %>% mutate(type = "Diff. defense system"),
                  tmp_random_genes,
                  tmp_random_colocalized) %>%
    mutate(reference = s, .before = 1)
  
  ecoli_rna_seq_defense_correlations = rbind(ecoli_rna_seq_defense_correlations, tmp_res)
}

# Customizing distribution for co-localized genes
ecoli_rna_seq_defense_correlations %>%
  left_join(ecoli_annotations %>% select(Gene1 = Geneid, Chr1 = Chr, Id1 = Id)) %>%
  left_join(ecoli_annotations %>% select(Gene2 = Geneid, Chr2 = Chr, Id2 = Id)) %>%
  filter(type %in% c("Same defense system", "Colocalized genes")) %>%
  mutate(dist = abs(Id2 - Id1)) %>%
  ggplot() +
  geom_density(aes(x = dist, y = after_stat(scaled), color = type))

ecoli_rna_seq_defense_correlations %>%
  left_join(ecoli_annotations %>% select(Gene1 = Geneid, Chr1 = Chr, Id1 = Id)) %>%
  left_join(ecoli_annotations %>% select(Gene2 = Geneid, Chr2 = Chr, Id2 = Id)) %>%
  filter(type == "Same defense system") %>%
  mutate(dist = abs(Id2 - Id1)) %>%
  group_by(dist) %>% 
  reframe(n = n()) %>%
  mutate(ratio = n / sum(n) * 300)

ecoli_rna_seq_defense_correlations %>%
  ggplot() +
  geom_violin(aes(x = corr, y = type)) +
  geom_jitter(aes(x = corr, y = type), width = 0, height = 0.1, size = 1, alpha = 0.3) +
  xlim(-1, 1) +
  facet_wrap(~reference) +
  theme_minimal()

ecoli_rna_seq_defense_correlations %>%
  ggplot() +
  geom_violin(aes(x = corr, y = type), colour = "grey60", fill = "grey60", alpha = .3) +
  geom_boxplot(aes(x = corr, y = type), colour = "grey30", fill = NA, width = 0.3) +
  xlim(-1, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2h-defense-corr.pdf", height = 40, width = 70, unit = "mm")  

pairwise.wilcox.test(ecoli_rna_seq_defense_correlations$corr, ecoli_rna_seq_defense_correlations$type)
ecoli_rna_seq_defense_correlations %>% group_by(type) %>% summarize(median(corr))

# Checking variability across defense type
ecoli_rna_seq_defense_correlations %>%
  filter(type == "Same defense system") %>%
  left_join(ecoli_defenses_annotations %>% select(Gene1 = Geneid, defense_system, defense_type)) %>%
  group_by(defense_type) %>%
  summarize(corr = median(corr),
            n = length(unique(defense_system))) %>%
  View

# Exploring correlation within systems -----

ecoli_rna_seq_defoperon_correlations = ecoli_rna_seq_defense_correlations %>%
  filter(type == "Same defense system") %>%
  left_join(ecoli_defenses_annotations %>% select(Gene1 = Geneid, defense_annotation1 = defense_annotation)) %>%
  left_join(ecoli_defenses_annotations %>% select(Gene2 = Geneid, defense_annotation2 = defense_annotation, defense_system, defense_type, defense_subtype))

ecoli_rna_seq_defoperon_correlations %>% View()

ecoli_rna_seq_defoperon_correlations_full = rbind(ecoli_rna_seq_defoperon_correlations, 
                                                  ecoli_rna_seq_defoperon_correlations %>% dplyr::rename(defense_annotation2 = defense_annotation1, defense_annotation1 = defense_annotation2))

ecoli_defenses_annotations %>%
  filter(defense_type == "Cas") %>%
  View()

ecoli_rna_seq_defoperon_correlations_full %>%
  filter(defense_type == "Cas") %>%
  ggplot() +
  geom_tile(aes(x = defense_annotation1, y = defense_annotation2, fill = corr)) +
  scico::scale_fill_scico(palette = "vik", begin = 0.8, end = 0.2, limits = c(-1 , 1)) +
  facet_grid(defense_subtype~reference, scales = "free", space = "free") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90))

ecoli_rna_seq_normalised %>%
  filter(grepl("_spacer|_repeat", Geneid)) %>%
  View()

p_crisr_operons_expr = NULL
for (s in strains_dict){
  crisr_operons_expr_tmp = ecoli_rna_seq_defoperon_correlations_full %>%
    filter(defense_type == "Cas" & reference == s) %>%
    mutate(defense_annotation1 = factor(defense_annotation1, levels = ecoli_defenses_annotations %>% arrange(Geneid) %>% pull(defense_annotation) %>% unique)) %>%
    mutate(defense_annotation2 = factor(defense_annotation2, levels = ecoli_defenses_annotations %>% arrange(Geneid) %>% pull(defense_annotation) %>% unique))
  if (nrow(crisr_operons_expr_tmp) == 0) next
  p_crisr_operons_expr = p_crisr_operons_expr | crisr_operons_expr_tmp %>%
    ggplot() +
    geom_tile(aes(x = defense_annotation1, y = defense_annotation2, fill = corr)) +
    scico::scale_fill_scico(palette = "vik", begin = 0.8, end = 0.2, limits = c(-1 , 1)) +
    ggtitle(s) +
    coord_fixed() +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90),
          legend.position = "none",
          text = element_text(size = 6),
          axis.title = element_blank())
}
(p_crisr_operons_expr) + plot_layout(nrow = 2)

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-Cas3-operons.pdf", height = 120, width = 220, unit = "mm")  

ecoli_rna_seq_defoperon_correlations_cas3 = ecoli_rna_seq_defoperon_correlations %>%
  filter(defense_type == "Cas") %>%
  mutate(Cas = ifelse(grepl("cas3", defense_annotation1) | grepl("cas3", defense_annotation2), "Cas3", "Others")) %>%
  rbind(ecoli_rna_seq_defoperon_correlations %>%
          filter(defense_type == "Cas") %>%
          mutate(Cas = "All"))

ecoli_rna_seq_defoperon_correlations_cas3 %>%
  ggplot() +
  geom_boxplot(aes(x = Cas, y = corr), outlier.shape = NA) +
  geom_jitter(aes(x = Cas, y = corr), width = 0.2, height = 0, size = 0.5) +
  ylab("Correlation coefficient") +
  theme_minimal() +
  ylim(-1, 1) +
  theme(text = element_text(size = 6),
        axis.title.x = element_blank())

ecoli_rna_seq_defoperon_correlations_cas3 %>% group_by(Cas) %>% summarize(corr = median(corr))
pairwise.wilcox.test(ecoli_rna_seq_defoperon_correlations_cas3$corr, ecoli_rna_seq_defoperon_correlations_cas3$Cas)

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2i-Cas3-corr.pdf", height = 60, width = 50, unit = "mm")  


ecoli_rna_seq_defoperon_correlations_full %>% 
  filter(defense_system == "NILS08-contig_1_CBASS_II_3") %>% 
  mutate(defense_annotation1 = factor(defense_annotation1, levels = c("CBASS__Sensing_SAVED", "CBASS__Cyclase_II", "CBASS__AG_E1_ThiF", "CBASS__Jab"))) %>%
  mutate(defense_annotation2 = factor(defense_annotation2, levels = c("CBASS__Sensing_SAVED", "CBASS__Cyclase_II", "CBASS__AG_E1_ThiF", "CBASS__Jab"))) %>%
  ggplot() +
  geom_tile(aes(x = defense_annotation1, y = defense_annotation2, fill = corr)) +
  geom_text(aes(x = defense_annotation1, y = defense_annotation2, label = round(corr, digits = 2)), size = 2) +
  scico::scale_fill_scico(palette = "vik", begin = 0.2, end = 0.8, limits = c(-1 , 1)) +
  theme_minimal() +
  coord_fixed() +
  theme(axis.text.x = element_text(angle = 90),
        axis.title = element_blank(),
        panel.grid.major = element_blank(),
        text = element_text(size = 6))

ecoli_annotations %>% filter(Geneid %in% c("NILS08-contig_1_3362", "NILS08-contig_1_3363", "NILS08-contig_1_3364", "NILS08-contig_1_3365"))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-J-CBASS-corr.pdf", height = 100, width = 100, unit = "mm")  

# Exploring correlation for specific defense proteins (e.g. effectors?) -----

ecoli_rna_seq_defoperon_correlations_full %>%
  group_by(defense_annotation1) %>%
  summarize(corr = median(corr), n_comp = n(), n_sys = length(unique(defense_system))) %>%
  View()

ecoli_rna_seq_defoperon_correlations_full %>%
  group_by(defense_annotation1) %>%
  mutate(meddian_corr = median(corr), n_comp = n(), n_sys = length(unique(defense_system))) %>%
  ungroup() %>%
  ggplot() +
  geom_boxplot(aes(y = fct_reorder(defense_annotation1, corr), x = corr)) +
  theme_minimal()

ecoli_rna_seq_defense_correlations %>%
  filter(type == "Same defense system") %>%
  left_join(ecoli_defenses_annotations %>% select(Gene1 = Geneid, Subtype1 = defense_subtype, Annotation1 = defense_annotation, Effector1 = Effector)) %>%
  left_join(ecoli_defenses_annotations %>% select(Gene2 = Geneid, Subtype2 = defense_subtype, Annotation2 = defense_annotation, Effector2 = Effector)) %>% 
  filter(Effector1 != "Cas" & Effector2 != "Cas") %>%
  View

ecoli_rna_seq_defense_correlations_effector = ecoli_rna_seq_defense_correlations %>%
  filter(type == "Same defense system") %>%
  left_join(ecoli_defenses_annotations %>% select(Gene1 = Geneid, Effector1 = Effector)) %>%
  left_join(ecoli_defenses_annotations %>% select(Gene2 = Geneid, Effector2 = Effector)) %>%
  filter(Effector1 %in% c("Yes", "Yes_not_certain", "No", "No_not_certain") & Effector2 %in% c("Yes", "Yes_not_certain", "No", "No_not_certain")) %>%
  mutate(Type = Effector1 %in% c("Yes", "Yes_not_certain") | Effector2 %in% c("Yes", "Yes_not_certain"))

ecoli_rna_seq_defense_correlations_effector %>%
  ggplot() +
  geom_violin(aes(x = corr, y = Type))

pairwise.wilcox.test(ecoli_rna_seq_defense_correlations_effector %>% pull(corr), ecoli_rna_seq_defense_correlations_effector %>% pull(Type))

ecoli_rna_seq_normalised_effector = ecoli_rna_seq_normalised %>%
  left_join(ecoli_defenses_annotations) %>%
  filter(Effector %in% c("Yes", "Yes_not_certain", "No", "No_not_certain"))

ecoli_rna_seq_normalised_effector %>%
  ggplot() +
  geom_violin(aes(x = clr, y = Effector))

# Summary of correlations to median defense system expression -----

defense_genes_expression = ecoli_rna_seq_normalised %>%
  select(reference, Geneid, run_accession, clr) %>%
  filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system, defense_genes_count)) %>%
  filter(defense_genes_count > 1)

defense_sys_expression = ecoli_rna_seq_normalised %>%
  select(reference, Geneid, run_accession, counts, clr) %>%
  filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system)) %>%
  group_by(reference, run_accession, defense_system) %>%
  summarize(median_clr = median(clr), detection = sum(counts > 0) / n()) %>%
  ungroup()

defense_genes_sys_expression = 
  defense_genes_expression %>%
  left_join(defense_sys_expression) %>% 
  mutate(delta = abs(median_clr - clr)) #%>%
  filter(detection == 1)

summary(lm(defense_genes_sys_expression$clr ~ defense_genes_sys_expression$median_clr + 0))
summary(lm(defense_genes_sys_expression$clr ~ defense_genes_sys_expression$median_clr*defense_genes_sys_expression$defense_genes_count + 0))
summary(lm(clr ~ median_clr + 0, data = defense_genes_sys_expression %>% filter(defense_genes_count > 4)))

defense_genes_sys_expression %>%
  ggplot(aes(x = median_clr, y = clr)) +
  geom_point(size = 1, alpha = 0.4) +
  geom_smooth(method = 'lm', formula = y ~ x + 0) +
  ggtitle("Linear model with Adj. R2: 0.83; p-value: < 2.2e-16") +
  xlab("Defense system median CLR") +
  ylab("Individual gene CLR") +
  facet_wrap(~defense_genes_count) +
  coord_fixed() +
  theme_minimal() +
  theme(text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-gene-system-lm.pdf", height = 210, width = 180, unit = "mm")  
ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-gene-system-lm.jpg", height = 210, width = 180, unit = "mm")  

defense_genes_sys_expression %>%
  ggplot(aes(x = median_clr, y = clr)) +
  geom_point(size = 0.3, color = "grey60", alpha = 0.4) +
  geom_smooth(method = 'lm', formula = y ~ x + 0, color = "black") +
  ggtitle("R2: 0.83") +
  ylab("Defense gene") +
  xlab("Defense system") +
  scale_y_continuous(breaks = c(-8, -4, 0, 4)) +
  coord_fixed() +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2k-gene-system-lm.pdf", height = 60, width = 60, unit = "mm")  


# Compare to operons -----

ecoli_operons = read_tsv("~/Pasteur/Projects/RNA-seq/data/transcriptomics/regulonDB/OperonSet.tsv", comment = "#") %>%
  filter(`6)numberOfGenes` > 1) %>%
  separate_rows(`7)operonGenes`, sep = ";")

ecoli_bw25113_operons = ecoli_annotations %>%
  filter(reference == "BW25113") %>%
  left_join(ecoli_operons %>% select(operon = `2)operonName`, operon_start = `3)firstGeneLeftPos`, operon_end = `4)lastGeneRightPos`, operon_strand = `5)strand`, operon_size = `6)numberOfGenes`, Gene = `7)operonGenes`)) %>%
  filter(!is.na(operon)) %>%
  group_by(operon) %>%
  mutate(operon_length = operon_end - operon_start + 1,
         match_length = max(End) - min(Start) + 1) %>%
  filter(operon_size == n() & operon_length == match_length) %>%
  ungroup()

length(unique(ecoli_bw25113_operons$operon))

ecoli_bw25113_expression = ecoli_rna_seq_normalised %>%
  filter(Geneid %in% ecoli_bw25113_operons$Geneid) %>% #  & counts > 2 --> no impact
  select(Geneid, run_accession, clr)

ecoli_bw25113_spread = ecoli_bw25113_expression %>%
  spread(key = Geneid, value = clr)

ecoli_bw25113_matrix = ecoli_bw25113_spread %>% select(-run_accession) %>% as.matrix()
row.names(ecoli_bw25113_matrix) = ecoli_bw25113_spread %>% pull(run_accession)

# Compute corr
ecoli_bw25113_corr = WGCNA::cor(ecoli_bw25113_matrix)
ecoli_bw25113_corr_reduced = ecoli_bw25113_corr
ecoli_bw25113_corr_reduced[upper.tri(ecoli_bw25113_corr_reduced, diag = T)] = NA
ecoli_bw25113_corr_reduced_tbl = as_tibble(ecoli_bw25113_corr_reduced) %>% 
  mutate(Gene1 = row.names(ecoli_bw25113_corr_reduced), .before = 1) %>% 
  gather(key = Gene2, value = corr, -Gene1) %>%
  filter(!is.na(corr))

# Explore correlations for defense genes 
ecoli_bw25113_correlations = ecoli_bw25113_corr_reduced_tbl %>%
  left_join(ecoli_bw25113_operons %>% select(Gene1 = Geneid, Operon1 = operon)) %>%
  left_join(ecoli_bw25113_operons %>% select(Gene2 = Geneid, Operon2 = operon)) %>%
  mutate(operon = ifelse(Operon1 == Operon2, "Same operon", "Different operons"))

ecoli_bw25113_correlations %>%
  ggplot() +
  geom_violin(aes(x = corr, y = operon))

ecoli_bw25113_expression_w_operons = ecoli_bw25113_expression %>%
  left_join(ecoli_bw25113_operons) %>%
  group_by(operon, run_accession) %>%
  mutate(operon_clr = median(clr)) %>%
  ungroup()

ecoli_bw25113_expression_w_operons %>%
  ggplot(aes(x = operon_clr, y = clr)) +
  geom_point(, alpha = 0.4) +
  geom_smooth(method = "lm") +
  facet_wrap(~operon_size) +
  ylab("Individual gene CLR") +
  xlab("Operon median CLR") +
  theme_minimal()

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-operons-lm.pdf", height = 210, width = 180, unit = "mm")  
ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-operons-lm.jpg", height = 210, width = 180, unit = "mm")  

summary(lm(ecoli_bw25113_expression_w_operons$clr ~ ecoli_bw25113_expression_w_operons$operon_clr + 0))
summary(lm(ecoli_bw25113_expression_w_operons$clr ~ ecoli_bw25113_expression_w_operons$operon_clr + ecoli_bw25113_expression_w_operons$operon_size + 0))
summary(lm(ecoli_bw25113_expression_w_operons$clr ~ ecoli_bw25113_expression_w_operons$operon_clr*ecoli_bw25113_expression_w_operons$operon_size + 0))
summary(lm(clr ~ operon_clr + 0, data = ecoli_bw25113_expression_w_operons %>% filter(operon_size > 3)))

