# The goal of this script is to plot the rank abundance curves

remove(list = ls())

# Libraries -----

library(gggenes)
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

# Process the RNA-seq data & DESeq2 results -----

ecoli_rna_seq_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz") %>%
  left_join(curated_strain_assignment) %>%
  left_join(ecoli_defense_annotations) %>%
  get_sample_metadata()

aggregated_results = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-DESEQ2.tsv.gz")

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

aggregated_results_defense_systems %>%
  filter(reference == "NILS44" & medium_1 %in% c("LB_NaCl", "LB_37_C") & medium_2 %in% c("LB_NaCl", "LB_37_C") & growth_1 == "ON" & growth_2 == "ON") %>%
  View

# RM Type II example in NILS44 -----

ecoli_rna_seq_normalised %>% filter(defense_system == "NILS44-contig_1_RM_Type_II_16") %>% pull(Geneid) %>% unique

ecoli_rna_seq_normalised %>%
  filter(Geneid %in% c("NILS44-contig_1_2958", "NILS44-contig_1_2959", "NILS44-contig_1_2960", "NILS44-contig_1_2961", "NILS44-contig_1_2962", "NILS44-contig_1_2963", "NILS44-contig_1_2964", "NILS44-contig_1_2965", "NILS44-contig_1_2966")) %>%
  select(Geneid, Start, End, Strand) %>%
  unique %>%
  arrange(Geneid)

p_boxplot = ecoli_rna_seq_normalised %>%
  filter(Geneid %in% c("NILS44-contig_1_2958", "NILS44-contig_1_2959", "NILS44-contig_1_2960", "NILS44-contig_1_2961", "NILS44-contig_1_2962", "NILS44-contig_1_2963", "NILS44-contig_1_2964", "NILS44-contig_1_2965", "NILS44-contig_1_2966")) %>%
  filter(Geneid %in% c("NILS44-contig_1_2961", "NILS44-contig_1_2962", "NILS44-contig_1_2963")) %>%
  filter(medium %in% c("LB + 10g/L NaCl", "LB 37°C") & growth == "ON") %>%
  ggplot() +
  geom_boxplot(aes(x = Geneid, y = clr, color = medium)) +
  geom_jitter(aes(x = Geneid, y = clr, color = medium, shape = qc_level)) +
  scale_shape_manual(values = c("good" = 16, "okay" = 15, "bad" = 4)) +
  scale_color_manual(values = c("LB 37°C" = "#FAA588", "LB + 10g/L NaCl" = "#185460")) +
  scale_y_continuous(limits = c(-4, 4), breaks = seq(-4, 4, 2), minor_breaks = seq(-3, 3, 2)) +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        text = element_text(size = 6),
        axis.title.x = element_blank())

p_genes = ecoli_rna_seq_normalised %>%
  filter(Geneid %in% c("NILS44-contig_1_2958", "NILS44-contig_1_2959", "NILS44-contig_1_2960", "NILS44-contig_1_2961", "NILS44-contig_1_2962", "NILS44-contig_1_2963", "NILS44-contig_1_2964", "NILS44-contig_1_2965", "NILS44-contig_1_2966")) %>%
  filter(Geneid %in% c("NILS44-contig_1_2961", "NILS44-contig_1_2962", "NILS44-contig_1_2963")) %>%
  select(Chr, Geneid, Start, End, Strand, defense_annotation, defense_system) %>%
  unique() %>%
  ggplot(aes(xmin = Start, xmax = End, y = Chr, forward = c("+" = T, "-" = F)[Strand], label = defense_annotation)) +
  geom_gene_arrow(fill = "grey50") +
  geom_gene_label(color = "white", size = 4) +
  scico::scale_fill_scico_d() +
  theme_genes()

p_boxplot / p_genes


# Temperature driven example -----

aggregated_results_defense_systems %>%
  filter(medium_1 %in% c("LB_20_C", "LB_37_C") & medium_2 %in% c("LB_20_C", "LB_37_C") & growth == "Same growth stage") %>%
  View

tbl_temp = ecoli_rna_seq_normalised %>%
  filter(defense_system == "NILS08-contig_1_Hna_4") %>%
  filter(medium %in% c("LB 20°C", "LB 37°C") & growth == "Expo") %>%
  filter(qc_level == "good") %>%
  group_by(defense_system, run_accession, medium) %>%
  summarize(clr = median(clr), Geneid = unique(defense_system))

plot_temp = tbl_temp %>%
  ggplot() +
  geom_boxplot(aes(x = Geneid, y = clr, color = medium)) +
  geom_jitter(aes(x = Geneid, y = clr, color = medium)) +
  scale_color_manual(values = c("LB 37°C" = "#FAA588", "LB 20°C" = "#185460")) +
  scale_y_continuous(limits = c(-4, 4), breaks = seq(-4, 4, 2), minor_breaks = seq(-3, 3, 2)) +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        text = element_text(size = 6),
        axis.title.x = element_blank())

# get stats
aggregated_results_defense_systems %>% filter(medium_1 %in% c("LB_20_C", "LB_37_C") & medium_2 %in% c("LB_20_C", "LB_37_C") & growth == "Same growth stage") %>% filter(defense_system == "NILS08-contig_1_Hna_4")
tbl_temp %>% group_by(medium) %>% summarize(med = median(clr)) %>% spread(key = medium, value = med) %>% mutate(log2FC = `LB 20°C` - `LB 37°C`)

# Minimal medium driven example -----

aggregated_results_defense_systems %>%
  filter(medium_1 %in% c("M9_glucose", "LB_37_C") & medium_2 %in% c("M9_glucose", "LB_37_C") & growth == "Same growth stage") %>%
  View

tbl_minimal = ecoli_rna_seq_normalised %>%
  filter(defense_system == "ECOR-44-contig_1_Zorya_TypeI_13") %>% 
  filter(medium %in% c("M9 +2% glucose", "LB 37°C") & growth == "ON") %>%
  filter(qc_level == "good") %>%
  group_by(defense_system, run_accession, medium) %>%
  summarize(clr = median(clr), Geneid = unique(defense_system))

plot_minimal = tbl_minimal %>%
  ggplot() +
  geom_boxplot(aes(x = Geneid, y = clr, color = medium)) +
  geom_jitter(aes(x = Geneid, y = clr, color = medium)) +
  scale_color_manual(values = c("LB 37°C" = "#FAA588", "M9 +2% glucose" = "#185460")) +
  scale_y_continuous(limits = c(-4, 4), breaks = seq(-4, 4, 2), minor_breaks = seq(-3, 3, 2)) +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        text = element_text(size = 6),
        axis.title.x = element_blank())

# get stats
aggregated_results_defense_systems %>% filter(medium_1 %in% c("M9_glucose", "LB_37_C") & medium_2 %in% c("M9_glucose", "LB_37_C") & growth == "Same growth stage") %>% filter(defense_system == "ECOR-44-contig_1_Zorya_TypeI_13")
tbl_minimal %>% group_by(medium) %>% summarize(med = median(clr)) %>% spread(key = medium, value = med) %>% mutate(log2FC = `M9 +2% glucose` - `LB 37°C`)

# pH driven example -----

aggregated_results_defense_systems %>%
  filter(medium_1 %in% c("LB_pH_5_25", "LB_37_C") & medium_2 %in% c("LB_pH_5_25", "LB_37_C") & growth == "Same growth stage") %>%
  View

tbl_pH = ecoli_rna_seq_normalised %>%
  filter(defense_system == "IAI46-contig_1_PD-T4-3_8") %>% 
  filter(medium %in% c("LB pH 5,25", "LB 37°C") & growth == "Expo") %>%
  filter(qc_level == "good") %>%
  group_by(defense_system, run_accession, medium) %>%
  summarize(clr = median(clr), Geneid = unique(defense_system))

plot_pH = tbl_pH %>%
  ggplot() +
  geom_boxplot(aes(x = Geneid, y = clr, color = medium)) +
  geom_jitter(aes(x = Geneid, y = clr, color = medium)) +
  scale_color_manual(values = c("LB 37°C" = "#FAA588", "LB pH 5,25" = "#185460")) +
  scale_y_continuous(limits = c(-4, 4), breaks = seq(-4, 4, 2), minor_breaks = seq(-3, 3, 2)) +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        text = element_text(size = 6),
        axis.title.x = element_blank())

# get stats
aggregated_results_defense_systems %>% filter(medium_1 %in% c("LB_pH_5_25", "LB_37_C") & medium_2 %in% c("LB_pH_5_25", "LB_37_C") & growth == "Same growth stage") %>% filter(defense_system == "IAI46-contig_1_PD-T4-3_8")
tbl_pH %>% group_by(medium) %>% summarize(med = median(clr)) %>% spread(key = medium, value = med) %>% mutate(log2FC = `LB pH 5,25` - `LB 37°C`)

# Growth driven example -----

aggregated_results_defense_systems %>%
  filter(medium_1 == "LB_37_C" & medium == "Same medium" & growth == "Diff. growth stage") %>%
  View

tbl_growth = ecoli_rna_seq_normalised %>%
  filter(defense_system == "536-contig_1_Thoeris_II_5") %>% 
  filter(medium == "LB + 10g/L NaCl") %>%
  filter(qc_level == "good") %>%
  group_by(defense_system, run_accession, growth) %>%
  summarize(clr = median(clr), Geneid = unique(defense_system))

plot_growth = tbl_growth %>%
  ggplot() +
  geom_boxplot(aes(x = Geneid, y = clr, color = growth)) +
  geom_jitter(aes(x = Geneid, y = clr, color = growth)) +
  scale_color_manual(values = c("Expo" = "#FAA588", "ON" = "#185460")) +
  scale_y_continuous(limits = c(-4, 4), breaks = seq(-4, 4, 2), minor_breaks = seq(-3, 3, 2)) +
  theme_minimal() +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        text = element_text(size = 6),
        axis.title.x = element_blank())

# get stats
aggregated_results_defense_systems %>% filter(medium == "Same medium" & growth == "Diff. growth stage") %>% filter(defense_system == "536-contig_1_Thoeris_II_5")
tbl_growth %>% group_by(growth) %>% summarize(med = median(clr)) %>% spread(key = growth, value = med) %>% mutate(log2FC = ON - Expo)

# Combine_plots for figure -----

p_boxplot + plot_spacer() + plot_temp + plot_minimal + plot_pH + plot_growth + plot_layout(nrow = 1)

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3-acdef-drivers.pdf", height = 40, width = 180 ,unit = 'mm')
