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
  filter(reference == "ECOR-46" & medium_1 %in% c("LB_20_C", "LB_37_C") & medium_2 %in% c("LB_20_C", "LB_37_C") & growth_1 == "ON" & growth_2 == "ON") %>%
  View

aggregated_results_defense_systems %>%
  filter(reference == "ECOR-46" & medium_1 %in% c("LB_20_C", "LB_37_C") & medium_2 %in% c("LB_20_C", "LB_37_C") & growth_1 == "Expo" & growth_2 == "Expo") %>%
  View

# CRISPR-Cas example in ECOR-46 -----

ecoli_rna_seq_normalised %>%
  filter(defense_system == "ECOR-46-contig_2_CAS_Class1-Subtype-I-E_19" & medium == "LB 20°C") %>%
  group_by(growth, Geneid) %>%
  summarize(med_rank = median(rank_percent),
            med_clr = median(clr)) %>%
  summarize(med_rank = median(med_rank),
            med_clr = median(med_clr))

ecoli_rna_seq_normalised %>%
  filter((defense_system == "ECOR-46-contig_2_CAS_Class1-Subtype-I-E_19" & medium == "LB 20°C") | (defense_system == "BW25113-contig_1_CAS_Class1-Subtype-I-E_11" & medium == "LB 37°C")) %>%
  group_by(reference, growth, medium, Geneid) %>%
  summarize(clr = median(clr)) %>%
  summarize(clr = median(clr))

p_boxplot = ecoli_rna_seq_normalised %>%
  filter(defense_system == "ECOR-46-contig_2_CAS_Class1-Subtype-I-E_19") %>%
  filter(medium %in% c("LB 20°C", "LB 37°C") & growth == "Expo") %>%
  ggplot() +
  geom_boxplot(aes(x = Geneid, y = clr, color = medium)) +
  geom_jitter(aes(x = Geneid, y = clr, color = medium, shape = qc_level)) +
  scale_shape_manual(values = c("good" = 16, "okay" = 15, "bad" = 4)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90))

p_genes = ecoli_rna_seq_normalised %>%
  filter(defense_system == "ECOR-46-contig_2_CAS_Class1-Subtype-I-E_19") %>%
  select(Chr, Geneid, Start, End, Strand, defense_annotation, defense_system) %>%
  unique() %>%
  ggplot(aes(xmin = Start, xmax = End, y = Chr, forward = c("+" = T, "-" = F)[Strand], label = defense_annotation)) +
  geom_gene_arrow(fill = "grey50") +
  geom_gene_label(color = "white", size = 4) +
  scico::scale_fill_scico_d() +
  theme_genes()

p_boxplot / p_genes

aggregated_results_defense_genes %>%
  filter(reference == "ECOR-46" & medium_1 %in% c("LB_20_C", "LB_37_C") & medium_2 %in% c("LB_20_C", "LB_37_C") & growth_1 == "ON" & growth_2 == "ON") %>%
  filter(defense_system == "ECOR-46-contig_2_CAS_Class1-Subtype-I-E_19") %>%
  View()

ecoli_rna_seq_normalised %>%
  filter(Geneid == "ECOR-46-contig_2_2195") %>%
  mutate(condition = paste0(medium, " (", growth, ")")) %>%
  ggplot() +
  geom_boxplot(aes(y = reorder(condition, clr, median), x = clr)) +
  geom_jitter(aes(y = reorder(condition, clr, median), x = clr), height = 0.2, width = 0) +
  theme_minimal()
