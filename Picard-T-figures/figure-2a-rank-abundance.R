# The goal of this script is to plot the rank abundance curves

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
ecoli_defense_annotations = get_ecoli_defense_annotation()

defense_proteins_list = ecoli_defenses %>% pull(Geneid) %>% unique()
lac_operon_list = googlesheets4::read_sheet(ss = "1Q2VWwzdZSoVWWGEKfBL8p33uKHn4oY_5p6ed74H1sYA", sheet = "Lac Operons") %>% filter(Gene %in% c("lacA", "lacZ", "lacY")) %>% pull(Geneid) %>% unique()
ribosomal_proteins_list = ecoli_annotations %>% filter(grepl("^rps|^rpl", Gene)) %>% pull(Geneid) %>% unique()
ftsYEX_list = ecoli_annotations %>% filter(grepl("ftsY|ftsX|ftsE", Gene)) %>% pull(Geneid) %>% unique()

gene_colors = c(
  "Defense proteins" = "#0F3C5F",
  "Ribosomal proteins" = "#FDB8C1",
  "ftsYEX" = "#C29037",
  "Lac operon" = "#48714E"
)

# Process the RNA-seq data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

ecoli_rna_seq_rank_var = ecoli_rna_seq_normalised %>%
  group_by(reference, Geneid) %>%
  summarize(median_clr = median(clr),
            quant3_clr = quantile(clr, 3/4),
            quant1_clr = quantile(clr, 1/4),
            variance_clr = var(clr),
            sd_clr = sd(clr)) %>%
  ungroup() %>%
  arrange(median_clr) %>%
  group_by(reference) %>%
  mutate(scaled_rank = 1:n()/n()) %>%
  ungroup()

ecoli_rna_seq_rank_var_markers = 
  ecoli_rna_seq_rank_var %>% filter(Geneid %in% ribosomal_proteins_list) %>% mutate(type = "Ribosomal proteins") %>%
  rbind(ecoli_rna_seq_rank_var %>% filter(Geneid %in% ftsYEX_list) %>% mutate(type = "ftsYEX")) %>%
  rbind(ecoli_rna_seq_rank_var %>% filter(Geneid %in% lac_operon_list) %>% mutate(type = "Lac operon")) %>%
  rbind(ecoli_rna_seq_rank_var %>% filter(Geneid %in% defense_proteins_list) %>% mutate(type = "Defense proteins"))

ecoli_rna_seq_defense_sd = ecoli_rna_seq_rank_var %>% 
  left_join(ecoli_rna_seq_rank_var_markers %>% select(Geneid, type)) %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system)) %>%
  mutate(defense_system = ifelse(type == "Defense proteins", defense_system, type)) %>%
  filter(!is.na(type)) %>%
  mutate(Geneid = ifelse(type != "Defense proteins", type, Geneid)) %>%
  group_by(Geneid, type, defense_system) %>%
  summarize(median_clr = median(median_clr),
            sd_clr = median(sd_clr)) %>%
  ungroup()

# Generate main figure plots -----

p_genes_example = ecoli_rna_seq_rank_var %>%
  filter(reference == "BW25113") %>% 
  ggplot() +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr), linewidth = 0.1, alpha = .5, color = "lightgrey") +
  geom_point(aes(x = scaled_rank, y = median_clr), size = 0.3, color = "grey") +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr, color = type), linewidth = 0.1, data = ecoli_rna_seq_rank_var_markers %>% filter(reference == "BW25113")) +
  geom_point(aes(x = scaled_rank, y = median_clr, color = type), size = 0.3, data = ecoli_rna_seq_rank_var_markers %>% filter(reference == "BW25113")) +
  ylab("Median CLR") +
  xlab("Genes ranked by expression (top %)") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(100, 75, 50, 25, 0)) +
  scale_y_continuous(limits = c(-17, 17), breaks = seq(-15, 15, 5)) +
  coord_cartesian(clip = 'off', expand = F) +
  scale_color_manual(values = gene_colors) +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text = element_text(size = 6),
        axis.title = element_text(size = 6),
        panel.grid.minor = element_blank())

ecoli_rna_seq_rank_var_markers %>% filter(reference == "BW25113") %>% filter(type == "Defense proteins") %>% left_join(ecoli_defenses) %>% View

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-A.pdf", p_genes_example, height = 50, width = 95 ,unit = 'mm')

p_clr = ecoli_rna_seq_rank_var %>%
  mutate(type = NA) %>%
  rbind(ecoli_rna_seq_rank_var_markers) %>%
  ggplot() +
  geom_density(aes(y = median_clr, fill = type, color = type), alpha = .3) +
  scale_color_manual(values = gene_colors, na.value = "lightgrey") +
  scale_fill_manual(values = gene_colors, na.value = "lightgrey") +
  ylab("Median CLR") +
  xlab("Density") +
  scale_y_continuous(limits = c(-17, 17), breaks = seq(-15, 15, 5)) +
  coord_cartesian(expand = F) +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "none",
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-B.pdf", p_clr, height = 50, width = 30 ,unit = 'mm')

p_sd1 = ecoli_rna_seq_defense_sd %>%
  ggplot() +
  geom_density_2d(aes(x = sd_clr, y = median_clr), colour = 'grey', linewidth = 0.2, data = ecoli_rna_seq_rank_var) +
  geom_point(aes(x = sd_clr, y = median_clr, color = type), size = .3) +
  #geom_point(aes(x = sd_clr, y = median_clr), color = 'red', size = 1, data = ecoli_rna_seq_defense_sd %>% filter(grepl('Gabija', defense_system))) +
  scale_color_manual(values = gene_colors, na.value = "lightgrey") +
  scale_y_continuous(limits = c(-17, 17), breaks = seq(-15, 15, 5)) +
  scale_x_continuous(limits = c(0, NA), breaks = seq(0, 2.5, 0.5)) +
  coord_cartesian(expand = F) +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 6),
        legend.position = 'none',
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-C.pdf", p_sd1, height = 32, width = 65 ,unit = 'mm')

ecoli_rna_seq_defense_sd %>% filter(type == "Defense proteins") %>% left_join(ecoli_defense_annotations) %>% View()

ecoli_rna_seq_defense_sd %>% left_join(ecoli_defense_annotations) %>% filter(defense_type == "Cas" & grepl("^BW25113|^BE|^BL21", defense_system)) %>% View()

p_rank = ecoli_rna_seq_rank_var_markers %>%
  mutate(type = factor(type, levels = rev(c("Ribosomal proteins", "ftsYEX", "Lac operon", "Defense proteins")))) %>%
  ggplot() +
  geom_boxplot(aes(x = scaled_rank, y = type, fill = type, color = type), alpha = .3, outliers = F) +
  scale_color_manual(values = gene_colors, na.value = "lightgrey") +
  scale_fill_manual(values = gene_colors, na.value = "lightgrey") +
  ylab("Density") +
  xlab("Genes (ranked by median CLR)") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(100, 75, 50, 25, 0)) +
  coord_cartesian(expand = F) +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "none")

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-D.pdf", p_rank, height = 50, width = 95 ,unit = 'mm')

ecoli_rna_seq_rank_var_markers %>% filter(type == "Ribosomal proteins") %>% pull(scaled_rank) %>% summary() 
ecoli_rna_seq_rank_var_markers %>% filter(type == "Ribosomal proteins") %>% pull(median_clr) %>% summary() 

ecoli_rna_seq_rank_var_markers %>% filter(type == "Lac operon") %>% pull(scaled_rank) %>% summary() 
ecoli_rna_seq_rank_var_markers %>% filter(type == "Lac operon") %>% pull(median_clr) %>% summary() 

ecoli_rna_seq_rank_var_markers %>% filter(type == "ftsYEX") %>% pull(scaled_rank) %>% summary() 
ecoli_rna_seq_rank_var_markers %>% filter(type == "ftsYEX") %>% pull(median_clr) %>% summary() 

ecoli_rna_seq_rank_var_markers %>% filter(type == "Defense proteins") %>% pull(scaled_rank) %>% summary() 
ecoli_rna_seq_rank_var_markers %>% filter(type == "Defense proteins") %>% pull(median_clr) %>% summary() 

# Suppl figure with all strains -----

p_genes_all_strains = ecoli_rna_seq_rank_var %>%
  ggplot() +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr), linewidth = 0.1, alpha = .5, color = "lightgrey") +
  geom_point(aes(x = scaled_rank, y = median_clr), size = 0.3, color = "grey") +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr, color = type), linewidth = 0.1, data = ecoli_rna_seq_rank_var_markers) +
  geom_point(aes(x = scaled_rank, y = median_clr, color = type), size = 0.3, data = ecoli_rna_seq_rank_var_markers) +
  ylab("Median CLR") +
  xlab("Genes ranked by expression (top %)") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(100, 75, 50, 25, 0)) +
  scale_y_continuous(limits = c(-20, 20), breaks = seq(-15, 15, 5)) +
  coord_cartesian(clip = 'off', expand = F) +
  scale_color_manual(values = gene_colors) +
  facet_wrap(~reference, nrow = 5) +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text = element_text(size = 6),
        axis.title = element_text(size = 6),
        strip.text = element_text(size = 6),
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-gene-rank-var-allstrains.jpg", p_genes_all_strains, height = 250, width = 180 ,unit = 'mm')

# Additional plots -----

p_genes = ecoli_rna_seq_rank_var %>%
  ggplot() +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr), linewidth = 0.1, alpha = .5, color = "lightgrey") +
  geom_point(aes(x = scaled_rank, y = median_clr), size = 0.5, color = "lightgrey") +
  geom_smooth(aes(x = scaled_rank, y = median_clr + sd_clr), colour = "grey") +
  geom_smooth(aes(x = scaled_rank, y = median_clr - sd_clr), colour = "grey") +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr, color = type), linewidth = 0.1, data = ecoli_rna_seq_rank_var_markers) +
  geom_point(aes(x = scaled_rank, y = median_clr, color = type), size = 0.5, data = ecoli_rna_seq_rank_var_markers) +
  ylab("Median CLR") +
  xlab("Genes") +
  ylim(-20, 20) +
  xlim(0, 1) +
  coord_cartesian(clip = 'off') +
  scale_color_manual(values = gene_colors, na.value = "lightgrey") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "none")

p_sd = ecoli_rna_seq_rank_var %>%
  mutate(type = NA) %>%
  rbind(ecoli_rna_seq_rank_var_markers) %>%
  ggplot() +
  geom_density(aes(x = sd_clr, fill = type, color = type), alpha = .3) +
  scale_color_manual(values = gene_colors, na.value = "lightgrey") +
  scale_fill_manual(values = gene_colors, na.value = "lightgrey") +
  ylab("Median CLR") +
  xlab("Scaled density") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "none")

wilcox.test(ecoli_rna_seq_rank_var %>% pull(sd_clr), ecoli_rna_seq_rank_var_markers %>% filter(type == "Defense proteins") %>% pull(sd_clr))

p_rank2 = ecoli_rna_seq_rank_var %>% 
  left_join(ecoli_rna_seq_rank_var_markers %>% select(Geneid, type)) %>%
  ggplot() +
  geom_density(aes(x = scaled_rank, fill = type, color = type), alpha = .3) +
  scale_color_manual(values = gene_colors, na.value = "lightgrey") +
  scale_fill_manual(values = gene_colors, na.value = "lightgrey") +
  ylab("Density") +
  xlab("Genes (ranked by median CLR)") +
  xlim(0, 1) +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.position = "none")

(
  ((p_genes | p_clr ) + plot_layout(widths = c(3, 1))) /
    ((p_rank | plot_spacer()) + plot_layout(widths = c(3, 1)))
) + plot_layout(heights = c(3, 1))


p_sd2 = ggplot() +
  geom_density(aes(x = sd_clr), color = "grey", fill = "grey", alpha = .2, linewidth = .3, data = ecoli_rna_seq_rank_var %>% mutate(sd_clr = ifelse(sd_clr >3, 3, sd_clr))) +
  geom_density(aes(x = sd_clr), color = "#0F3C5F", fill = "#0F3C5F", alpha = .2, linewidth = .3, data = ecoli_rna_seq_rank_var_markers %>% filter(type == "Defense proteins")) +
  xlab("Standard deviation of centered-log2 ratios") +
  xlim(0, 3) +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 6),
        axis.title.x = element_text(size = 6))

p_sd1 / p_sd2 + plot_layout(heights = c(3, 1))