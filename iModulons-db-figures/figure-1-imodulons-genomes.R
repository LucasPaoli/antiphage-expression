# The goal of this script is to look at the correlations between gene expressions

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

imodulons_defenses = get_imodulons_defense() 

imodulons_mges = googlesheets4::read_sheet(ss = "1tgX7r34FW78dVbhew2o64T5nwJEhWs656QdnqZwPIlQ", sheet = "Contig overview") %>% rename(reference = strain, Chr = contig)

imodulons_prophages = get_imodulons_prophage_genes()

# Colours -----

color_palette_chr = c(
  "chromosome" = "#3F637F",
  "plasmid" = "#899563",
  "phage" = "#FBB7A0",
  "prophage" = "#A3B4C1",
  "unknown" = "grey75"
)

# Generate the plots -----

imodulons_mges %>% 
  group_by(reference, genomad) %>%
  summarize(n_contigs = n()) %>% 
  ungroup() %>%
  mutate(reference = factor(reference, levels = rev(names(sort(imodulons_species_dict)))),
         genomad = factor(genomad, levels = rev(c("chromosome", "plasmid", "phage", "unknown")))) %>%
  ggplot() +
  geom_col(aes(x = n_contigs, y = reference, fill = genomad)) + 
  theme_minimal() +
  scale_x_continuous(limits = c(0, 12), breaks = seq(0, 12, 2)) +
  scale_fill_manual(values = color_palette_chr) +
  xlab("Number of contigs") +
  theme_minimal() +
  theme(legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.title.y = element_blank(),
    text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-1-E.pdf", width = 40, height = 50, unit = "mm")

imodulons_defenses %>%
  left_join(imodulons_prophages %>% select(reference, Chr, Geneid) %>% mutate(prophage = "prophage")) %>%
  left_join(imodulons_mges) %>% 
  mutate(genomad = ifelse(is.na(prophage), genomad, prophage)) %>%
  select(reference, Chr, defense_system, genomad) %>% 
  unique %>%
  group_by(reference, genomad) %>%
  summarize(n_defenses = n()) %>% 
  ungroup() %>%
  mutate(reference = factor(reference, levels = rev(names(sort(imodulons_species_dict)))),
         genomad = factor(genomad, levels = rev(c("chromosome", "prophage", "plasmid", "unknown")))) %>%
  ggplot() +
  geom_col(aes(x = n_defenses, y = reference, fill = genomad)) + 
  scale_x_continuous(limits = c(0, 16), breaks = seq(0, 16, 2)) +
  scale_fill_manual(values = color_palette_chr) +
  xlab("Number of defense systems") +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-1-F.pdf", width = 40, height = 50, unit = "mm")

library(treemapify)

imodulons_defenses %>%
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

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-1-G.pdf", height = 50*1.5, width = 80*1.5, unit = "mm")  


