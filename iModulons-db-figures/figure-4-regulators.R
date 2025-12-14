# The goal of this script is to look at the correlations between gene expressions

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

imodulons_defenses_metadata = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-DEFENSES-SUMMARY.tsv.gz")

read_trn_data = function(path = "/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/", species = imodulons_dataset_dict){
  # This function reads, processes and compiles the imodulons annotation files..
  res = NULL
  for (s in names(species)){
    trn = read_csv(paste0(path, species[s],  '/trn.csv'))
    if (all(c("regulator", "gene_id") %in% names(trn))){
      trn = trn %>% select(regulator, im_gene_id = gene_id)
    }
    res = rbind(res, trn %>% mutate(reference = s, .before = 1))
  }
  return(res)
}

imodulons_gff_summary = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-GFFs.tsv.gz")

# Colours -----

color_palette_chr = c(
  "Regulator" = "#3F647E",
  "Known regulator" = "#3F647E",
  "iModulon" = "#8C9A6A",
  "Both" = "#3F8C9E",
  "Unknown" = "grey75",
  "No known regulator"= "grey75",
  "Not in an iModulon"= "grey75"
)

# Generate the plots -----

imodulons_defenses_metadata %>%
  group_by(reference, defense_system) %>%
  summarize(iModulon = any(!is.na(iModulon)),
            regulator = any(!is.na(regulator))) %>%
  mutate(category = case_when(
    iModulon & regulator ~ "Both",
    iModulon ~ "iModulon",
    regulator ~ "Regulator",
    .default = "Unknown"
  )) %>%
  group_by(reference, category) %>%
  summarize(n = n()) %>%
  ungroup() %>%
  mutate(species = factor(imodulons_species_dict[reference], levels = rev(sort(imodulons_species_dict)))) %>%
  mutate(category = factor(category, levels = rev(c("Both", "Regulator", "iModulon", "Unknown")))) %>%
  ggplot() +
  geom_col(aes(x = n, y = species, fill = category)) + 
  scale_fill_manual(values = color_palette_chr) +
  xlab("Number of defense systems") +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6))

imodulons_defenses_metadata %>%
  mutate(iModulon = !is.na(iModulon),
         regulator = !is.na(regulator)) %>%
  mutate(category = case_when(
    iModulon & regulator ~ "Both",
    iModulon ~ "iModulon",
    regulator ~ "Regulator",
    .default = "Unknown"
  )) %>%
  group_by(reference, category) %>%
  summarize(n = n()) %>%
  ungroup() %>%
  mutate(species = factor(imodulons_species_dict[reference], levels = rev(sort(imodulons_species_dict)))) %>%
  mutate(category = factor(category, levels = rev(c("Both", "Regulator", "iModulon", "Unknown")))) %>%
  ggplot() +
  geom_col(aes(x = n, y = species, fill = category)) + 
  scale_fill_manual(values = color_palette_chr) +
  xlab("Number of defense systems") +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.title.y = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-regulators.pdf", height = 50*1.5, width = 80*1.5, unit = "mm")  

library(ggalluvial)

sankey_data = imodulons_defenses_metadata %>%
  group_by(defense_system) %>%
  summarize(iModulon_lgl = any(!is.na(iModulon)),
            regulator_lgl = any(!is.na(regulator))) %>%
  mutate(category = case_when(
    iModulon_lgl & regulator_lgl ~ "Both",
    iModulon_lgl ~ "iModulon",
    regulator_lgl ~ "Regulator",
    .default = "Unknown"
  )) %>%
  mutate(
    iModulon_chr = factor(ifelse(iModulon_lgl, "iModulon", "Not in an iModulon"), levels = rev(c("iModulon", "Not in an iModulon"))),
    regulator_chr = factor(ifelse(regulator_lgl, "Known regulator", "No known regulator"), levels = rev(c("Known regulator", "No known regulator"))),
    freq = 1
  )

sankey_data %>%
  ggplot(aes(axis1 = iModulon_chr,
             axis2 = regulator_chr,
             y = freq)) +
  geom_alluvium(aes(fill = category), alpha = .7) +
  geom_stratum(aes(fill = after_stat(stratum)), color = "black") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
  scale_fill_manual(values = color_palette_chr) +
  coord_flip() +
  theme_void() +
  theme(legend.position = "none",
        text = element_text(size = 6))

sankey_data %>% filter(!iModulon_lgl & !regulator_lgl) %>% View #nrow / nrow(sankey_data)

imodulons_defenses_metadata %>%
  separate_rows(regulator, sep = ";") %>%
  filter(!is.na(regulator)) %>%
  select(reference, defense_system, regulator) %>%
  unique() %>% 
  group_by(regulator) %>%
  summarize(sp = paste0(unique(reference), collapse = ';'),
            n = n()) %>%
  left_join(imodulons_gff_summary %>% select(regulator = im_gene_id, gene_product)) %>%
  View()

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-4-regulators.pdf", height = 27, width = 55, unit = "mm")  
