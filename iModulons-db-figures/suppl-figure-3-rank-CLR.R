# The goal of this script is to look at the correlations between gene expressions

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

# Colours -----

gene_colors = c(
  "Defense proteins" = "#0F3C5F",
  "Ribosomal proteins" = "#FDB8C1",
  "ftsYEX" = "#C29037",
  "Lac operon" = "#48714E"
)

# Annotations -----

imodulons_gff_summary = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-GFFs.tsv.gz")
imodulons_defenses_metadata = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-DEFENSES-SUMMARY.tsv.gz")

defense_proteins_list = imodulons_defenses_metadata %>% pull(im_gene_id) %>% unique()
lac_operon_list = imodulons_gff_summary %>% filter(grepl("lacA|lacZ|lacY", gene_name) & reference == "ecoli") %>% pull(im_gene_id) %>% unique()
imodulons_gff_summary %>% filter(grepl("^rps|^rpl", gene_name)) %>% group_by(reference) %>% summarize(n = n())
ribosomal_proteins_list = imodulons_gff_summary %>% filter(grepl("^rps|^rpl", gene_name)) %>% pull(im_gene_id) %>% unique()
imodulons_gff_summary %>% filter(grepl("ftsY|ftsX|ftsE", gene_name)) %>% group_by(reference) %>% summarize(n = n())
ftsYEX_list = imodulons_gff_summary %>% filter(grepl("ftsY|ftsX|ftsE", gene_name)) %>% pull(im_gene_id) %>% unique()

# Process RNA-seq data -----

imodulons_expression_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-EXPRESSION.tsv.gz")

imodulons_rna_seq_rank_var = imodulons_expression_normalised %>%
  mutate(clr = im_logtpm) %>%
  group_by(reference, im_gene_id) %>%
  summarize(median_clr = median(clr),
            quant3_clr = quantile(clr, 3/4),
            quant1_clr = quantile(clr, 1/4),
            variance_clr = var(clr),
            sd_clr = sd(clr)) %>%
  ungroup() %>%
  arrange(median_clr) %>%
  group_by(reference) %>%
  mutate(scaled_rank = 1:n()/n()) %>%
  ungroup() %>%
  mutate(sp = factor(imodulons_species_dict[reference], levels = c("Pseudomonas syringae", "Streptomyces albidoflavus", "Salmonella enterica", "Pseudomonas aeruginosa",
                                                                   "Acinetobacter baumannii", "Escherichia coli", "Bacillus subtilis", "Vibrio natriegens", "Pseudomonas putida",
                                                                   "Mycobacterium tuberculosis", "Staphylococcus aureus", "Synechococcus elongatus", "Sulfolobus acidocaldarius", "Streptococcus pyogenes")))

imodulons_rna_seq_rank_var_markers = imodulons_rna_seq_rank_var %>% filter(im_gene_id %in% defense_proteins_list) %>% mutate(type = "Defense proteins") #%>%
  rbind(imodulons_rna_seq_rank_var %>% filter(im_gene_id %in% ribosomal_proteins_list) %>% mutate(type = "Ribosomal proteins")) %>%
  rbind(imodulons_rna_seq_rank_var %>% filter(im_gene_id %in% ftsYEX_list) %>% mutate(type = "ftsYEX")) %>%
  rbind(imodulons_rna_seq_rank_var %>% filter(im_gene_id %in% lac_operon_list) %>% mutate(type = "Lac operon"))

imodulons_rna_seq_defense_sd = imodulons_rna_seq_rank_var %>% 
  left_join(imodulons_rna_seq_rank_var_markers %>% select(im_gene_id, type)) %>%
  left_join(imodulons_defenses_metadata %>% select(im_gene_id, defense_system)) %>%
  mutate(defense_system = ifelse(type == "Defense proteins", defense_system, type)) %>%
  filter(!is.na(type)) %>%
  mutate(im_gene_id = ifelse(type != "Defense proteins", type, im_gene_id)) %>%
  group_by(im_gene_id, type, defense_system) %>%
  summarize(median_clr = median(median_clr),
            sd_clr = median(sd_clr)) %>%
  ungroup()

# Generate the plots -----

summary(imodulons_rna_seq_rank_var$median_clr)

p_genes_all_species = imodulons_rna_seq_rank_var %>%
  ggplot() +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr), linewidth = 0.1, alpha = .5, color = "lightgrey") +
  geom_point(aes(x = scaled_rank, y = median_clr), size = 0.3, color = "grey") +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr, color = type), linewidth = 0.1, data = imodulons_rna_seq_rank_var_markers) +
  geom_point(aes(x = scaled_rank, y = median_clr, color = type), size = 0.3, data = imodulons_rna_seq_rank_var_markers) +
  ylab("Median CLR") +
  xlab("Genes ranked by expression (top %)") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(100, 75, 50, 25, 0)) +
  scale_y_continuous(breaks = seq(-10, 10, 2)) +
  coord_cartesian(clip = 'off', expand = F) +
  scale_color_manual(values = gene_colors) +
  facet_wrap(~sp, nrow = 5, scales = "free_y") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text = element_text(size = 6),
        axis.title = element_text(size = 6),
        strip.text = element_text(size = 6),
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-gene-rank-var-allsp.jpg", p_genes_all_species, height = 250, width = 180 ,unit = 'mm')

