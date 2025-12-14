# The goal of this script is to plot the heatmap

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

# Curated strain assignment:
curated_strain_assignment = googlesheets4::read_sheet(ss = "1HlRD11rCVbQhV9oSYrdiOrGbQCxC6uliqP1EHIERvlo", sheet = "Curated pangenome clustering") %>% select(run_accession, reference = cluster_strain, expected_strain, qc_level)

ecoli_defenses = get_ecoli_defense()
ecoli_annotations = get_bakta_annotations_from_gff()
ecoli_defense_annotations = get_ecoli_defense_annotation()

# Process the RNA-seq data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  mutate(clr = ifelse(qc_level %in% c("good", "okay"), clr, NA))

defense_sys_expression = ecoli_rna_seq_normalised %>%
  select(reference, Geneid, run_accession, clr) %>%
  filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system)) %>%
  get_sample_metadata() %>%
  mutate(sample_id = gsub("B[0-9]+-", "", run_accession),
         facet = paste0(medium, ":", growth)) %>%
  group_by(reference, sample_id, facet, defense_system) %>%
  summarize(clr = median(clr)) %>%
  ungroup() 

# Plot heatmap -----

141*36
nrow(defense_sys_expression)
summary(defense_sys_expression$clr)

defense_sys_expression %>% 
  mutate(facet = factor(facet, levels = c("LB 37°C:Expo", "LB 37°C:ON", "LB 20°C:Expo", "LB 20°C:ON", "LB + 10g/L NaCl:Expo", "LB + 10g/L NaCl:ON", "LB pH 5,25:Expo", "LB pH 5,25:ON", "LB pH 8,75:Expo", "LB pH 8,75:ON", "M9 +2% glucose:Expo", "M9 +2% glucose:ON"))) %>%
  ggplot() +
  geom_tile(aes(y = sample_id, x = defense_system, fill = clr), color = "white") +
  facet_grid(facet ~ reference, scales = "free", space = "free", switch = 'both', ) +
  scico::scale_fill_scico(palette = "vik", midpoint = 0, na.value = "grey80", breaks = c(-8, -6, -4, -2, 0, 2, 4, 6)) +
  coord_fixed() +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        strip.text.y.left = element_text(angle = 0),
        panel.spacing = unit(0.5, "mm"),
        legend.position = "bottom")

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/Figure-1-J.pdf", height = 150, width = 450, unit = "mm")  

defense_sys_expression %>% 
  mutate(facet = factor(facet, levels = c("LB 37°C:Expo", "LB 37°C:ON", "LB 20°C:Expo", "LB 20°C:ON", "LB + 10g/L NaCl:Expo", "LB + 10g/L NaCl:ON", "LB pH 5,25:Expo", "LB pH 5,25:ON", "LB pH 8,75:Expo", "LB pH 8,75:ON", "M9 +2% glucose:Expo", "M9 +2% glucose:ON"))) %>%
  ggplot() +
  geom_tile(aes(y = sample_id, x = defense_system, fill = clr), color = "white") +
  facet_grid(facet ~ reference, scales = "free", space = "free", switch = 'both', ) +
  scico::scale_fill_scico(palette = "vik", midpoint = 0, na.value = "grey80", breaks = c(-8, -6, -4, -2, 0, 2, 4, 6)) +
  coord_fixed() +
  theme_void() +
  theme(axis.text = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(0.1, 'mm'),
        legend.position = "none")

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/Figure-1-J.void.pdf", height = 39, width = 130, unit = "mm")  
