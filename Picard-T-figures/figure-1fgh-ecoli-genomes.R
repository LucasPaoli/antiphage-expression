# The goal of this script is to look at the correlations between gene expressions

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

ecoli_defenses = get_ecoli_defense() 

mge_annotations = googlesheets4::read_sheet(ss = "1GcYLZgxK6yh4ogQWaq1KlHZ4RKP5-CURbXft8M1M4VQ", sheet = "Contig overview") %>% rename(reference = strain, Chr = contig)

strains_phylo_order = c("BE", "BW25113", "NILS08", "BL21", "NILS04", "ECOR-44", "BDX03", "ECOR-46", "ECOR-49", "NILS19", "LM33", "NILS44", "IAI46", "381A", "536")

prophages = get_prophage_genes()

# Colours -----

color_palette_chr = c(
  "chromosome" = "#3F637F",
  "plasmid" = "#899563",
  "phage" = "#FBB7A0",
  "prophage" = "#A3B4C1",
  "unknown" = "grey75"
)

# Generate the plots -----

mge_annotations %>% 
  group_by(reference, genomad) %>%
  summarize(n_contigs = n()) %>% 
  ungroup() %>%
  mutate(reference = factor(reference, levels = rev(strains_phylo_order)),
         genomad = factor(genomad, levels = rev(c("chromosome", "plasmid", "phage", "unknown")))) %>%
  ggplot() +
  geom_col(aes(x = n_contigs, y = reference, fill = genomad)) + 
  theme_minimal() +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  scale_fill_manual(values = color_palette_chr) +
  xlab("Number of contigs") +
  theme_minimal() +
  theme(legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.title.y = element_blank(),
    text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-1-A.pdf", width = 40, height = 50, unit = "mm")

ecoli_defenses %>%
  left_join(prophages %>% select(reference, Chr, Geneid) %>% mutate(prophage = "prophage")) %>%
  left_join(mge_annotations) %>% 
  mutate(genomad = ifelse(is.na(prophage), genomad, prophage)) %>%
  select(reference, Chr, defense_system, genomad) %>% 
  unique %>%
  group_by(reference, genomad) %>%
  summarize(n_defenses = n()) %>% 
  ungroup() %>%
  mutate(reference = factor(reference, levels = rev(strains_phylo_order)),
         genomad = factor(genomad, levels = rev(c("chromosome", "prophage", "plasmid", "unknown")))) %>%
  ggplot() +
  geom_col(aes(x = n_defenses, y = reference, fill = genomad)) + 
  scale_x_continuous(breaks = seq(0, 16, 2)) +
  scale_fill_manual(values = color_palette_chr) +
  xlab("Number of defense systems") +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-1-B.pdf", width = 40, height = 50, unit = "mm")

library(treemapify)

ecoli_defenses %>%
  select(reference, Chr, defense_system, defense_type) %>% 
  unique() %>%
  group_by(defense_type) %>%
  summarize(n_defenses = n()) %>%
  ggplot(aes(area = n_defenses, group = defense_type, fill = defense_type, label = defense_type)) +
  geom_treemap() +
  geom_treemap_text(colour = "white", place = "centre", grow = TRUE, reflow = TRUE) +
  scico::scale_fill_scico_d() +
  theme(legend.position = "none") +
  theme(text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-1-C.pdf", height = 50*1.5, width = 80*1.5, unit = "mm")  


