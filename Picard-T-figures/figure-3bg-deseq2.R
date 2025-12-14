# The goal of this script is to analyse the DESeq2 results

remove(list = ls())

# Libraries -----

library(DESeq2)
library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

compute_frac_DE_media <- function(tbl, treatment, control, pval_threshold = 0.05, log2FC_threshold = 1, direction = F, strain = F){
  
  tbl_filt = tbl %>%
    filter(medium_1 %in% c(treatment, control) & medium_2 %in% c(treatment, control) & medium != "Same medium" & growth == "Same growth stage") %>%
    mutate(
      log2FoldChange = ifelse(medium_1 == control, -log2FoldChange, log2FoldChange),
      medium_1 = ifelse(medium_1 == control, control, treatment),
      medium_2 = ifelse(medium_2 == treatment, treatment, control)
    ) %>%
    mutate(direction = sign(log2FoldChange))
  
  assertthat::assert_that(all(tbl_filt$growth_1 == tbl_filt$growth_2))
  
  if (direction & strain){
    res = tbl_filt %>%
      mutate(growth = growth_1) %>%
      group_by(growth, reference) %>%
      mutate(n = n()) %>%
      group_by(growth, direction, reference) %>%
      summarize(medium = treatment,
                n_sig = sum(padj <= pval_threshold & log2FC_abs >= log2FC_threshold, na.rm = T),
                n = unique(n),
                odds_ratio = n_sig / unique(n)) %>%
      ungroup() %>%
      filter(!direction %in% c(0, NA))
  } else if (direction){
  res = tbl_filt %>%
    mutate(growth = growth_1) %>%
    group_by(growth) %>%
    mutate(n = n()) %>%
    group_by(growth, direction) %>%
    summarize(medium = treatment,
              n_sig = sum(padj <= pval_threshold & log2FC_abs >= log2FC_threshold, na.rm = T),
              n = unique(n),
              odds_ratio = n_sig / unique(n)) %>%
    ungroup() %>%
    filter(!direction %in% c(0, NA))
  } else {
    res = tbl_filt %>%
      mutate(growth = growth_1) %>%
      group_by(growth) %>%
      summarize(medium = treatment,
                n_sig = sum(padj <= pval_threshold & log2FC_abs >= log2FC_threshold, na.rm = T),
                n = n(),
                odds_ratio = n_sig / n()) %>%
      ungroup()
  }
  
  return(res)
}

compute_frac_DE_growth <- function(tbl, treatment = "ON", control = "Expo", pval_threshold = 0.05, log2FC_threshold = 1, direction = F, strain = F){
  
  tbl_filt = tbl %>%
    filter(medium == "Same medium" & growth == "Diff. growth stage") %>% 
    mutate(
      log2FoldChange = ifelse(growth_1 == control, -log2FoldChange, log2FoldChange),
      growth_1 = ifelse(growth_1 == control, control, treatment),
      growth_2 = ifelse(growth_2 == treatment, treatment, control)
    ) %>%
    mutate(direction = sign(log2FoldChange))
  
  assertthat::assert_that(all(tbl_filt$medium_1 == tbl_filt$medium_2))
  
  if (direction & strain){
    res = tbl_filt %>%
      mutate(medium = medium_1) %>%
      group_by(medium, reference) %>%
      mutate(n = n()) %>%
      group_by(medium, direction, reference) %>%
      summarize(growth = "Comparison",
                n_sig = sum(padj <= pval_threshold & log2FC_abs >= log2FC_threshold, na.rm = T),
                n = unique(n),
                odds_ratio = n_sig / unique(n)) %>%
      ungroup() %>%
      filter(!direction %in% c(0, NA))
  } else if (direction){
  res = tbl_filt %>%
    mutate(medium = medium_1) %>%
    group_by(medium) %>%
    mutate(n = n()) %>%
    group_by(medium, direction) %>%
    summarize(growth = "Comparison",
              n_sig = sum(padj <= pval_threshold & log2FC_abs >= log2FC_threshold, na.rm = T),
              n = unique(n),
              odds_ratio = n_sig / unique(n)) %>%
    ungroup() %>%
    filter(!direction %in% c(0, NA))
  } else {
    res = tbl_filt %>%
      mutate(medium = medium_1) %>%
      group_by(medium) %>%
      summarize(growth = "Comparison",
                n_sig = sum(padj <= pval_threshold & log2FC_abs >= log2FC_threshold, na.rm = T),
                n = n(),
                odds_ratio = n_sig / n()) %>%
      ungroup()
  }
  
  return(res)
}

# Load the DESeq2 results -----

aggregated_results = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-DESEQ2.tsv.gz")

ecoli_defenses = get_ecoli_defense()
ecoli_annotations = get_bakta_annotations_from_gff()
ecoli_defense_annotations = get_ecoli_defense_annotation()

# Process DESEQ2 results -----

aggregated_results_defense_genes = aggregated_results %>%
  filter(Geneid %in% ecoli_defenses$Geneid) %>%
  left_join(ecoli_defenses) %>%
  mutate(log2FC_abs = abs(log2FoldChange)) %>%
  mutate(medium_1 = gsub("_at_.*", "", condition_1),
         growth_1 = gsub(".*_at_", "", condition_1),
         medium_2 = gsub("_at_.*", "", condition_2),
         growth_2 = gsub(".*_at_", "", condition_2)) %>%
  mutate(medium = ifelse(medium_1 == medium_2, "Same medium", "Diff. medium"),
         growth = ifelse(growth_1 == growth_2, "Same growth stage", "Diff. growth stage"))

aggregated_results_defense_systems = aggregated_results %>%
  filter(Geneid %in% ecoli_defenses$Geneid) %>%
  left_join(ecoli_defenses) %>%
  group_by(reference, defense_system, condition_1, condition_2) %>%
  summarize(log2FoldChange = median(log2FoldChange, na.rm = T),
            padj = poolr::fisher(padj[!is.na(padj)])$p) %>% 
  ungroup() %>%
  mutate(log2FC_abs = abs(log2FoldChange)) %>%
  mutate(medium_1 = gsub("_at_.*", "", condition_1),
         growth_1 = gsub(".*_at_", "", condition_1),
         medium_2 = gsub("_at_.*", "", condition_2),
         growth_2 = gsub(".*_at_", "", condition_2)) %>%
  mutate(medium = ifelse(medium_1 == medium_2, "Same medium", "Diff. medium"),
         growth = ifelse(growth_1 == growth_2, "Same growth stage", "Diff. growth stage"))

aggregated_results_control = aggregated_results %>%
  mutate(log2FC_abs = abs(log2FoldChange)) %>%
  mutate(medium_1 = gsub("_at_.*", "", condition_1),
         growth_1 = gsub(".*_at_", "", condition_1),
         medium_2 = gsub("_at_.*", "", condition_2),
         growth_2 = gsub(".*_at_", "", condition_2)) %>%
  mutate(medium = ifelse(medium_1 == medium_2, "Same medium", "Diff. medium"),
         growth = ifelse(growth_1 == growth_2, "Same growth stage", "Diff. growth stage"))

# Main plot with perc of DE -----

pval_threshold = 0.05
log2FC_threshold = 1

aggregated_results_defense_genes %>% mutate(DE = pval_threshold <= pval_threshold & log2FC_abs >= log2FC_threshold) %>% pull(DE) %>% table / nrow(aggregated_results_defense_genes)
aggregated_results_defense_systems %>% mutate(DE = padj <= pval_threshold & log2FC_abs >= log2FC_threshold) %>% pull(DE) %>% table / nrow(aggregated_results_defense_systems)
aggregated_results_control %>% mutate(DE = padj <= pval_threshold & log2FC_abs >= log2FC_threshold) %>% pull(DE) %>% table / nrow(aggregated_results_control)

DE_summary_defense_systems = 
  rbind(
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_20_C", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_NaCl", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_pH_5_25", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_pH_8_75", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_defense_systems, "M9_glucose", "LB_37_C"),
    compute_frac_DE_growth(aggregated_results_defense_systems)) %>%
  mutate(medium = factor(medium, levels = rev(c("LB_37_C", "LB_20_C", "LB_NaCl", "LB_pH_5_25", "LB_pH_8_75", "M9_glucose"))),
         growth = factor(growth, levels = c("Expo", "ON", "Comparison")))

DE_summary_control =
  rbind(
    compute_frac_DE_media(aggregated_results_control, "LB_20_C", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_control, "LB_NaCl", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_control, "LB_pH_5_25", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_control, "LB_pH_8_75", "LB_37_C"),
    compute_frac_DE_media(aggregated_results_control, "M9_glucose", "LB_37_C"),
    compute_frac_DE_growth(aggregated_results_control)) %>%
  mutate(medium = factor(medium, levels = rev(c("LB_37_C", "LB_20_C", "LB_NaCl", "LB_pH_5_25", "LB_pH_8_75", "M9_glucose"))),
         growth = factor(growth, levels = c("Expo", "ON", "Comparison")))

DE_summary_defense_systems %>%
  ggplot() +
  geom_col(aes(x = 100*odds_ratio, y = medium), fill = "grey60") +
  geom_segment(aes(x = 100*odds_ratio, xend = 100*odds_ratio, y = as.numeric(medium) - 0.45, yend = as.numeric(medium) + 0.45),
               linewidth = 0.5, linetype = "dashed", data = DE_summary_control) +
  xlab("Percentage of differentially expressed defense systems") +
  #scale_x_continuous(limits = c(0, 55), breaks = c(0, 10, 20, 30, 40, 50)) +
  facet_grid(~ growth) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        text = element_text(size = 6),
        axis.title.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3-conditions-de-defenses.pdf", height = 40, width = 90 ,unit = 'mm')

# Main plot with up/down regulation -----

DE_summary_defense_systems_dir = 
  rbind(
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_20_C", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_NaCl", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_pH_5_25", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_pH_8_75", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "M9_glucose", "LB_37_C", direction = T),
    compute_frac_DE_growth(aggregated_results_defense_systems, direction = T)) %>%
  mutate(medium = factor(medium, levels = rev(c("LB_37_C", "LB_20_C", "LB_NaCl", "LB_pH_5_25", "LB_pH_8_75", "M9_glucose"))),
         growth = factor(growth, levels = c("Expo", "ON", "Comparison")))

DE_summary_control_dir =
  rbind(
    compute_frac_DE_media(aggregated_results_control, "LB_20_C", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_control, "LB_NaCl", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_control, "LB_pH_5_25", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_control, "LB_pH_8_75", "LB_37_C", direction = T),
    compute_frac_DE_media(aggregated_results_control, "M9_glucose", "LB_37_C", direction = T),
    compute_frac_DE_growth(aggregated_results_control, direction = T)) %>%
  mutate(medium = factor(medium, levels = rev(c("LB_37_C", "LB_20_C", "LB_NaCl", "LB_pH_5_25", "LB_pH_8_75", "M9_glucose"))),
         growth = factor(growth, levels = c("Expo", "ON", "Comparison")))

DE_summary_defense_systems_dir %>%
  ggplot() +
  geom_col(aes(x = direction*100*odds_ratio, y = medium, fill = as.character(direction)), alpha = 0.9) +
  geom_vline(xintercept = 0, color = "white") +
  geom_segment(aes(x = direction*100*odds_ratio, xend = direction*100*odds_ratio, y = as.numeric(medium) - 0.45, yend = as.numeric(medium) + 0.45),
               linewidth = 0.5, linetype = "dashed", data = DE_summary_control_dir) +
  xlab("Percentage of differentially expressed defense systems") +
  scale_x_continuous(limits = c(-40, 40), breaks = seq(-40, 40, 10)) +
  scale_fill_manual(values = c("#CA8258", "#619EBD")) +
  facet_grid(~ growth) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        text = element_text(size = 6),
        axis.title.y = element_blank(),
        legend.position = "none")

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3-conditions-de-defenses-direction.pdf", height = 40, width = 90 ,unit = 'mm')

# Suppl plot with up/down regulation at strain level -----

DE_strain_summary_defense_systems_dir = 
  rbind(
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_20_C", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_NaCl", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_pH_5_25", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "LB_pH_8_75", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_defense_systems, "M9_glucose", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_growth(aggregated_results_defense_systems, direction = T, strain = T)) %>%
  mutate(medium = factor(medium, levels = c("LB_37_C", "LB_20_C", "LB_NaCl", "LB_pH_5_25", "LB_pH_8_75", "M9_glucose")),
         growth = factor(growth, levels = c("Expo", "ON", "Comparison")))

DE_strain_summary_control_dir =
  rbind(
    compute_frac_DE_media(aggregated_results_control, "LB_20_C", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_control, "LB_NaCl", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_control, "LB_pH_5_25", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_control, "LB_pH_8_75", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_media(aggregated_results_control, "M9_glucose", "LB_37_C", direction = T, strain = T),
    compute_frac_DE_growth(aggregated_results_control, direction = T, strain = T)) %>%
  mutate(medium = factor(medium, levels = c("LB_37_C", "LB_20_C", "LB_NaCl", "LB_pH_5_25", "LB_pH_8_75", "M9_glucose")),
         growth = factor(growth, levels = c("Expo", "ON", "Comparison")))

DE_strain_summary_defense_systems_dir %>% 
  ggplot() +
  geom_col(aes(x = direction*100*odds_ratio, y = reference, fill = as.character(direction)), alpha = 0.9) +
  geom_vline(xintercept = 0, color = "white") +
  geom_point(aes(x = direction*100*odds_ratio, y = reference), data = DE_strain_summary_control_dir, size = 1, shape = 124) +
  xlab("Percentage of differentially expressed defense systems") +
  scale_fill_manual(values = c("#CA8258", "#619EBD")) +
  facet_grid(medium ~ growth, switch = 'y') +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        text = element_text(size = 6),
        axis.title.y = element_blank(),
        legend.position = "none")

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-conditions-de-defenses-direction-strains.jpg", height = 180, width = 120 ,unit = 'mm')

# Volcano plot for RM Type II from NILS44 -----

rm_deseq2_data = aggregated_results_defense_genes %>% 
  filter(reference == "NILS44" & condition_1 == "LB_37_C_at_ON" & condition_2 == "LB_NaCl_at_ON" & defense_system == "NILS44-contig_1_RM_Type_II_16") %>% 
  mutate(log2FoldChange = -log2FoldChange)

aggregated_results_control %>%
  filter(reference == "NILS44" & condition_1 == "LB_37_C_at_ON" & condition_2 == "LB_NaCl_at_ON") %>% 
  mutate(log2FoldChange = -log2FoldChange) %>%
  mutate(log2FoldChange = ifelse(log2FoldChange > 10, 10, log2FoldChange),
         log2FoldChange = ifelse(log2FoldChange < -10, -10, log2FoldChange),
         padj = ifelse(padj < 10**-15, 10**-15, padj)) %>%
  ggplot() +
  geom_point(aes(x = log2FoldChange, y = -log10(padj)), size = 0.1, color = "lightgrey", alpha = 0.3) +
  geom_point(aes(x = log2FoldChange, y = -log10(padj)), size = 0.5, color = "orange", data = rm_deseq2_data) +
  geom_hline(yintercept = -log10(0.05), color = 'darkgrey') + geom_vline(xintercept = -1, color = 'darkgrey') + geom_vline(xintercept = 1, color = 'darkgrey') +
  xlim(-10, 10) +
  theme_minimal() +
  theme(legend.position = 'none',
        text = element_text(size = 6),
        panel.grid.minor = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3-RM-volcano.pdf", height = 40, width = 30 ,unit = 'mm')
