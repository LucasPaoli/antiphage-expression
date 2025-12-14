# The goal of this script is to generate the imodulons plot for figure 1

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

color_palette = c(
  "CRISPR-Cas" = "#6B7B3C",
  "RM" = "#FBB7A0",
  "Other" = "#0F3C5F"
)

# Load data -----

imodulons_expression_normalised = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-EXPRESSION.tsv.gz")
imodulons_defenses_metadata = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-DEFENSES-SUMMARY.tsv.gz")

table(is.na(imodulons_defenses_metadata$im_gene_id))
imodulons_defenses_metadata %>% filter(im_gene_id %in% im_gene_id[duplicated(im_gene_id)])

# Rank plot -----

imodulons_expression_normalised %>%
  filter(im_gene_id %in% imodulons_defenses_metadata$im_gene_id) %>%
  mutate(species = imodulons_species_dict[reference]) %>%
  ggplot() +
  #geom_vline(xintercept = 50, linetype = "dashed", color = "grey70") +
  geom_boxplot(aes(y = reorder(species, rank_percent, median), x = rank_percent), alpha = .2, outlier.shape = NA) +
  xlab("Ranked expression (top %)") +
  scale_x_reverse() +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        axis.text.y = element_text(face = "italic"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-E-rank.pdf", width = 90, height = 50, unit = "mm")

# Log2FC plot -----

defense_expression_delta = imodulons_expression_normalised %>%
  filter(im_gene_id %in% imodulons_defenses_metadata$im_gene_id) %>%
  left_join(imodulons_defenses_metadata %>% filter(!is.na(im_gene_id)) %>% select(im_gene_id, defense_type)) %>%
  group_by(reference, defense_type, im_gene_id) %>%
  summarize(log2FC = max(clr) - min(clr)) %>%
  ungroup() %>%
  mutate(binned_log2FC = floor(log2FC)) %>%
  mutate(category = factor(case_when(defense_type == "Cas" ~ "CRISPR-Cas",
                                     defense_type == "RM" ~ "RM",
                                     .default = "Other"), levels = rev(c("RM", "CRISPR-Cas", "Other"))))

defense_expression_delta %>%
  ggplot() +
  geom_bar(aes(x = binned_log2FC, fill = category), position = ggpp::position_stacknudge(x = 0.5), alpha = .8) +
  geom_vline(xintercept = 2) +
  xlab("Max. Log2-Fold Change") + # https://github.com/avsastry/modulome-workflow/blob/d955534f8579a48a69d3f4bea6a3198160ed93c3/2_process_data/bin/assemble_tpm.py#L33
  ylab("Number of defense system") +
  scale_x_continuous(breaks = c(0:12), limits = c(0, 12)) +
  scale_fill_manual(values = color_palette) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        text = element_text(size = 6))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-2-G-log2FC.pdf", height = 40, width = 80, unit = "mm")  

nrow(defense_expression_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 1)) / nrow(defense_expression_delta)
nrow(defense_expression_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 2)) / nrow(defense_expression_delta)

# Control with all genes

all_expression_delta = imodulons_expression_normalised %>%
  group_by(reference, im_gene_id) %>%
  summarize(log2FC = max(clr) - min(clr)) %>%
  ungroup()

all_expression_delta %>%
  ggplot() +
  geom_density(aes(x = log2FC)) +
  geom_vline(xintercept = 2) +
  scale_x_continuous(breaks = c(0:12), limits = c(0, NA)) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        text = element_text(size = 6))

summary(all_expression_delta$log2FC)
summary(defense_expression_delta$log2FC)
nrow(all_expression_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 1)) / nrow(all_expression_delta)
nrow(all_expression_delta %>% mutate(binned_log2FC = floor(log2FC)) %>% filter(binned_log2FC >= 2)) / nrow(all_expression_delta)

ks.test(all_expression_delta$log2FC, defense_expression_delta$log2FC)
wilcox.test(all_expression_delta$log2FC, defense_expression_delta$log2FC)

rbind(
  all_expression_delta %>% mutate(type = "all"),
  defense_expression_delta %>% mutate(type = "defense") %>% select(-category, -defense_type, -binned_log2FC)
) %>%
  ggplot() +
  geom_boxplot(aes(x = log2FC, y = type), outliers = F) +
  facet_grid(reference~.) +
  theme_minimal()

rbind(
  all_expression_delta %>% mutate(type = "all"),
  defense_expression_delta %>% mutate(type = "defense") %>% select(-category, -defense_type, -binned_log2FC)
) %>%
  group_by(reference) %>%
  summarize(pval = wilcox.test(log2FC[type == "all"], log2FC[type == "defense"])$p.value,
            mean_delta = mean(log2FC[type == "all"]) - mean(log2FC[type == "defense"]),
            median_delta = median(log2FC[type == "all"]) - median(log2FC[type == "defense"])) %>%
  mutate(padj = p.adjust(pval, method = "fdr"))

# Rank plot with species or types -----

# What is the expression rank of defense systems?
defense_expression_summary_plot = defense_expression_summary %>%
  mutate(system = paste0(gsub("proteins-ordered_", "", sys_id), " (", species, ")")) %>%
  group_by(type, subtype, species, sample_accession, system) %>%
  summarize(rank_percent = median(rank_percent)) %>%
  ungroup() %>%
  arrange(type, subtype) %>%
  mutate(system = factor(system, levels = unique(system)))

defense_expression_summary_plot %>%
  #ggplot(aes(x = rank_percent, y = system)) +
  ggplot(aes(x = rank_percent, y = reorder(as.factor(system), rank_percent, FUN = median))) +
  geom_boxplot(fill = NA, width = 0.6, outlier.shape = NA) +
  geom_vline(xintercept = 50, linetype = "dashed", colour = "grey") +
  geom_vline(xintercept = c(25, 75), linetype = "dotted", colour = "lightgrey") +
  geom_vline(xintercept = c(1, 100), linetype = "dotted", colour = "grey90") +
  xlim(1, 100) +
  facet_grid(species~., scales = "free_y", space = "free_y") +
  xlab("Ranked expression (top X %)") +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  theme(axis.title.y = element_blank(),
        axis.title.x = element_text(size = 6),
        axis.text = element_text(size = 6),
        strip.text = element_text(size = 5),
        panel.spacing = unit(.5, 'mm'))

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-defense-expression-type.pdf", height = 220, width = 120, unit = "mm")  
ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-defense-expression-species.pdf", height = 220, width = 120, unit = "mm")  
