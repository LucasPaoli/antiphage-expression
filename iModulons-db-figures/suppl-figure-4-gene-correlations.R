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

imodulons_defenses = get_imodulons_defense() 

# Load data -----

defense_genes_summary = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/Imodulons-RNA-seq-defense_genes_summary-results.tsv.gz")

# Gene-gene correlations -----

# Are the different genes from a system co-expressed?
defense_genes_summary %>%
  ggplot(aes(x = coef, y = comparison)) +
  geom_violin(aes(x = coef, y = comparison), colour = "grey60", fill = "grey60", alpha = .3) +
  geom_boxplot(aes(x = coef, y = comparison), colour = "grey30", fill = NA, width = 0.3, outliers = F) +
  xlim(-1, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-defense-modulons-correlations.jpg", height = 60, width = 80, unit = "mm")  