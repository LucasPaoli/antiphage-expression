# The goal of this script is to look at the medcorr between defense and prophages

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
ecoli_defense_annotations = get_ecoli_defense_annotation()

color_palette = c(
  "CRISPR-Cas" = "#6B7B3C",
   "RM" = "#FBB7A0",
  "Other" = "#0F3C5F"
)

# Process the RNA-seq data -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  filter(qc_level %in% c("good", "okay"))

defense_genes_delta = ecoli_rna_seq_normalised %>%
  filter(counts > 1) %>%
  select(reference, Geneid, run_accession, clr) %>%
  filter(Geneid %in% (ecoli_defenses %>% pull(Geneid))) %>%
  group_by(reference, Geneid) %>%
  summarize(log2FC = max(clr) - min(clr)) %>%
  ungroup() %>%
  left_join(ecoli_defenses %>% select(Geneid, defense_system, defense_type, defense_subtype)) %>%
  mutate(category = factor(case_when(defense_type == "Cas" ~ "CRISPR-Cas",
                              defense_type == "RM" ~ "RM",
                              .default = "Other"), levels = rev(c("RM", "CRISPR-Cas", "Other"))))

defense_genes_delta %>%
  mutate(binned_log2FC = floor(log2FC)) %>%
  ggplot() +
  #geom_bar(aes(x = binned_log2FC), position = ggpp::position_stacknudge(x = 0.5)) +
  geom_bar(aes(x = binned_log2FC, fill = category), position = ggpp::position_stacknudge(x = 0.5), alpha = .8) +
  #geom_bar(aes(x = binned_log2FC, fill = reference), position = ggpp::position_stacknudge(x = 0.5)) +
  geom_vline(xintercept = 2) +
  scale_x_continuous(breaks = c(0:12), limits = c(0, 12)) +
  scale_fill_manual(values = color_palette) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-F-ecoli-defense-genes-var.pdf", height = 40, width = 80, unit = "mm")  

summary(defense_genes_delta$log2FC)
nrow(defense_genes_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 1)) / nrow(defense_genes_delta)
nrow(defense_genes_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 2)) / nrow(defense_genes_delta)
View(defense_genes_delta %>% left_join(ecoli_defense_annotations))

all_genes_delta = ecoli_rna_seq_normalised %>%
  filter(counts > 1) %>%
  select(reference, Geneid, run_accession, clr) %>%
  group_by(reference, Geneid) %>%
  summarize(log2FC = max(clr) - min(clr)) %>%
  ungroup()

all_genes_delta %>%
  ggplot() +
  geom_density(aes(x = log2FC)) +
  geom_vline(xintercept = 2) +
  scale_x_continuous(breaks = c(0:12), limits = c(0, NA)) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        text = element_text(size = 6))

summary(all_genes_delta$log2FC)
summary(defense_genes_delta$log2FC)
nrow(all_genes_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 1)) / nrow(all_genes_delta)
nrow(all_genes_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 2)) / nrow(all_genes_delta)

ks.test(all_genes_delta$log2FC, defense_genes_delta$log2FC)
wilcox.test(all_genes_delta$log2FC, defense_genes_delta$log2FC)

