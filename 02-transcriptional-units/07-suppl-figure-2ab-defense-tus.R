# The goal of this script is to produce panels A and B of Suppl. Figure 2, and the tables on defense systems as TUs:
# (a) TU structure of multi-gene defense systems (context for Reviewer 1, 3a-b)
# (b) defense genes vs the other genes of their island: defense genes of other systems, embedded non-defense genes
#     on the same TU or on another TU, and flanking genes (Reviewer 1, 3c)
# (c) predicted promoter strength vs observed expression of TU-leading genes (Reviewer 2, 1: promoter)
# (d) translation initiation (OSTIR TIR) of defense genes relative to the genome (Reviewer 2, 1: RBS)
# (e) predicted promoter strength of the leading gene of defense TUs against the other TUs of the same strains
# (f) translation initiation of defense genes against the non-defense genes sharing their TUs, and the genome
#     (e) and (f) are the aggregate of (c) and (d): are defense systems intrinsically weakly transcribed and translated?
#     Both scores are ranks within a strain, (e) among the TU-leading genes that carry a promoter prediction and (f)
#     among all CDS of the genome, so the genome background of (f) is uniform and its median is the dashed line at 50.
#     Unlike (d), (e) and (f) take every defense system on the TU map, not only the multi-gene ones.
# Supplementary tables: TU structure of each system, non-defense genes sharing defense TUs (candidates)

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

pair_correlations_table = paste0(tables_dir, "E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz")   # 05-defense-tu-correlations.R
defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")   # written by 04-defense-tu-tables.R

structure_levels = c("single TU", "split (same strand)", "split (opposite-strand insertion)", "split (both strands)", "not on TU map")
structure_colors = setNames(c("#619EBD", "#CA8258", "#FAA588", "#A3B4C1", "grey90"), structure_levels)
island_levels = c("Defense - defense, other system", "Defense - embedded, same TU", "Defense - embedded, other TU", "Defense - flanking")


effector_group = function(effector, annotation){
  case_when(grepl("^cas3", annotation) ~ "Cas3",
            effector == "Cas" ~ "Other Cas",
            effector %in% c("Yes", "Yes_not_certain", "Yes_both") ~ "Effector",
            effector %in% c("No", "No_not_certain") ~ "Non-effector",
            TRUE ~ "Not annotated")
}

theme_tus = function(){
  # Not the shared theme_tus() of 00-utilities: this panel keeps its legend and its y axis title
  theme_minimal() +
    theme(text = element_text(size = 6),
          plot.title = element_text(size = 6, face = "bold"),
          legend.key.size = unit(2, "mm"),
          panel.grid.minor = element_blank())
}

# Load input data -----

pair_method = figure2_method           # (b): as Figure 2f-h (00-utilities)
pair_adjustment = figure2_adjustment
pair_correlations = read_tsv(pair_correlations_table) %>% filter(type %in% island_levels) %>%
  filter(samples == display_samples, method == pair_method, adjustment == pair_adjustment)   # 05 computes every option
systems = readxl::read_excel(defense_tus_file, sheet = "systems")
genes = readxl::read_excel(defense_tus_file, sheet = "genes") %>%
  mutate(across(c(ostir_tir, ostir_tir_percentile, promoter_tx_rate, promoter_tx_percentile, median_clr), as_number))
candidates = readxl::read_excel(defense_tus_file, sheet = "candidates")
tus = readxl::read_excel(defense_tus_file, sheet = "tus") %>%
  mutate(across(c(ostir_tir, ostir_tir_percentile, promoter_tx_rate, promoter_tx_percentile, leading_median_clr), as_number))
effectors = read_curated(ss = suppl_table_1_ss, sheet = "Defense effectors") %>% unique()

assertthat::assert_that(!any(duplicated(effectors$defense_annotation)))

# Process the input data -----

multi_gene_systems = systems %>%
  filter(multi_gene) %>%
  mutate(tu_structure = factor(tu_structure, levels = structure_levels),
         type_plot = fct_lump_min(type, min = 3, other_level = "Other"))   # display: types with < 3 multi-gene systems grouped

defense_genes = genes %>%
  filter(defense_gene, sys_id %in% multi_gene_systems$sys_id) %>%
  left_join(effectors) %>%
  mutate(role = effector_group(Effector, defense_annotation),
         tu_leading = tu_position == 1)

# (a) TU structure: architecture splits (both strands, opposite-strand insertion) cannot be one TU
multi_gene_systems %>% count(tu_structure) %>% mutate(fraction = round(n / sum(n), 3))
multi_gene_systems %>% summarize(n = n(), single_tu = sum(tu_structure == "single TU"),
                                 single_tu_among_possible = sum(tu_structure == "single TU") / sum(tu_structure %in% c("single TU", "split (same strand)")))
multi_gene_systems %>% filter(grepl("split", tu_structure)) %>% select(sys_id, type, subtype, n_genes, n_tus, tu_structure) %>% print(n = Inf)

# (b) Islands
pair_correlations %>% group_by(type) %>% summarize(n_pairs = n(), n_islands = length(unique(group)), median_corr = round(median(corr), 3))
pairwise.wilcox.test(pair_correlations$corr, pair_correlations$type, p.adjust.method = "BH")

# (c) Promoter vs expression of TU-leading genes (percentiles within strain)
tus_scored = tus %>%
  filter(!is.na(promoter_tx_rate), !is.na(leading_median_clr)) %>%
  group_by(reference) %>%
  mutate(expression_percentile = rank(leading_median_clr) / n() * 100) %>%
  ungroup()
tus_scored %>% group_by(reference) %>% summarize(n = n(), rho = round(cor(promoter_tx_rate, leading_median_clr, method = "spearman"), 3)) %>% print(n = 20)
cor.test(tus_scored$promoter_tx_percentile, tus_scored$expression_percentile, method = "spearman", exact = FALSE)
tus_scored %>% group_by(defense_tu) %>% summarize(n = n(), promoter_percentile = median(promoter_tx_percentile), expression_percentile = median(expression_percentile))
wilcox.test(promoter_tx_percentile ~ defense_tu, data = tus_scored)
wilcox.test(expression_percentile ~ defense_tu, data = tus_scored)

# (d) Translation initiation of defense genes (genome percentile within strain; the genome is uniform 0-100)
defense_genes %>% summarize(n = sum(!is.na(ostir_tir_percentile)), median_tir_percentile = median(ostir_tir_percentile, na.rm = T))
wilcox.test(defense_genes$ostir_tir_percentile, mu = 50)
defense_genes %>% filter(!is.na(ostir_tir_percentile)) %>% group_by(role) %>% summarize(n = n(), median_tir_percentile = median(ostir_tir_percentile))
kruskal.test(ostir_tir_percentile ~ role, data = defense_genes %>% filter(role != "Not annotated"))
wilcox.test(ostir_tir_percentile ~ role, data = defense_genes %>% filter(role %in% c("Cas3", "Other Cas")))
defense_genes %>% filter(role == "Cas3") %>% select(reference, sys_id, defense_annotation, tu_position, ostir_tir_percentile)

# (e) Promoter strength of defense TUs against the other TUs of the same strains
promoter_groups = tus %>%
  filter(!is.na(promoter_tx_percentile)) %>%
  mutate(group = factor(if_else(defense_tu, "Defense TUs", "Other TUs"), levels = c("Defense TUs", "Other TUs")))
promoter_groups %>% group_by(group) %>% summarize(n = n(), median_percentile = round(median(promoter_tx_percentile), 1))
wilcox.test(promoter_tx_percentile ~ group, data = promoter_groups)
wilcox.test(promoter_groups$promoter_tx_percentile[promoter_groups$group == "Defense TUs"], mu = 50)

# (f) Translation initiation of defense genes against the non-defense genes of the same TUs
tir_groups = genes %>%
  filter(!is.na(ostir_tir_percentile)) %>%
  mutate(group = factor(if_else(defense_gene, "Defense genes", "Non-defense genes of the same TUs"),
                        levels = c("Defense genes", "Non-defense genes of the same TUs")))
tir_groups %>% group_by(group) %>% summarize(n = n(), median_percentile = round(median(ostir_tir_percentile), 1))
wilcox.test(ostir_tir_percentile ~ group, data = tir_groups)
wilcox.test(tir_groups$ostir_tir_percentile[tir_groups$group == "Defense genes"], mu = 50)   # against the genome

# Generate the plots -----

p_structure = multi_gene_systems %>%
  mutate(type_plot = fct_rev(fct_relevel(fct_infreq(type_plot), "Other", after = Inf))) %>%
  ggplot() +
  geom_bar(aes(y = type_plot, fill = tu_structure)) +
  scale_fill_manual(values = structure_colors, drop = TRUE) +
  ggtitle("a") +
  xlab("Multi-gene defense systems") +
  theme_tus() +
  theme(axis.title.y = element_blank(),
        legend.title = element_blank(),
        legend.position = "bottom",
        panel.grid.major.y = element_blank()) +
  guides(fill = guide_legend(ncol = 1))

p_islands = pair_correlations %>%
  add_count(type, name = "n_pairs") %>%
  mutate(label = paste0(type, " (", n_pairs, ")"),
         label = fct_reorder(label, match(type, island_levels), .desc = TRUE)) %>%
  ggplot(aes(x = corr, y = label)) +
  geom_violin(colour = "grey60", fill = "grey60", alpha = .3) +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.3, outlier.shape = NA) +
  xlim(-1, 1) +
  ggtitle("b") +
  xlab("Correlation coefficient") +
  theme_tus() +
  theme(axis.title.y = element_blank(),
        panel.grid.major.y = element_blank())

p_promoter = tus_scored %>%
  arrange(defense_tu) %>%
  ggplot(aes(x = promoter_tx_percentile, y = expression_percentile)) +
  geom_point(aes(colour = defense_tu, size = defense_tu, alpha = defense_tu)) +
  scale_colour_manual(values = c("TRUE" = "#CA8258", "FALSE" = "grey60"), labels = c("TRUE" = "Defense TU", "FALSE" = "Other TU"), name = NULL) +
  scale_size_manual(values = c("TRUE" = 0.8, "FALSE" = 0.1), guide = "none") +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.2), guide = "none") +
  scale_x_continuous(breaks = c(0, 50, 100)) +
  scale_y_continuous(breaks = c(0, 50, 100)) +
  coord_fixed() +
  ggtitle("c") +
  xlab("Predicted promoter strength (percentile)") +
  ylab("Expression of the TU-leading gene (percentile)") +
  theme_tus() +
  theme(legend.position = "bottom")

p_tir = defense_genes %>%
  filter(!is.na(ostir_tir_percentile), role != "Not annotated") %>%
  mutate(role = fct_reorder(role, ostir_tir_percentile, median)) %>%
  ggplot(aes(x = ostir_tir_percentile, y = role)) +
  geom_vline(xintercept = 50, colour = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_jitter(height = 0.15, width = 0, size = 0.4, colour = "grey60") +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.3, outlier.shape = NA) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  ggtitle("d") +
  xlab("Translation initiation rate (OSTIR, genome percentile)") +
  theme_tus() +
  theme(axis.title.y = element_blank(),
        panel.grid.major.y = element_blank())

p_promoter_box = promoter_groups %>%
  add_count(group) %>%
  mutate(label = fct_reorder(paste0(group, " (", n, ")"), as.integer(group), .desc = TRUE)) %>%
  ggplot(aes(x = promoter_tx_percentile, y = label)) +
  geom_vline(xintercept = 50, colour = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_violin(colour = "grey60", fill = "grey60", alpha = .3, linewidth = 0.2) +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.3, outlier.shape = NA) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  ggtitle("e") +
  xlab("Predicted promoter strength (percentile)") +
  theme_tus() +
  theme(axis.title.y = element_blank(),
        panel.grid.major.y = element_blank())

p_tir_box = tir_groups %>%
  add_count(group) %>%
  mutate(label = fct_reorder(paste0(str_wrap(group, 24), " (", n, ")"), as.integer(group), .desc = TRUE)) %>%
  ggplot(aes(x = ostir_tir_percentile, y = label)) +
  geom_vline(xintercept = 50, colour = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_violin(colour = "grey60", fill = "grey60", alpha = .3, linewidth = 0.2) +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.3, outlier.shape = NA) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  ggtitle("f") +
  xlab("Translation initiation rate (OSTIR, genome percentile)") +
  theme_tus() +
  theme(axis.title.y = element_blank(),
        panel.grid.major.y = element_blank())

(p_structure | p_islands) / (p_promoter | p_tir) / (p_promoter_box | p_tir_box) + plot_layout(heights = c(1, 1, 0.6))

ggsave(paste0(qc_dir, "defense-tus.pdf"), height = 180, width = 180, unit = "mm")

# Save the panels for 00-utilities/figure-panels.R (A and B of Suppl. Figure 2) -----

saveRDS(list(promoter_box = p_promoter_box, tir_box = p_tir_box), paste0(panels_dir, "panels-tu-suppl.rds"))

# Supplementary tables -----

multi_gene_systems %>%
  select(reference, sys_id, type, subtype, n_genes, n_strands, n_tus, tu_structure, tu_ids, n_other_defense_genes_on_tus, n_non_defense_genes_on_tus, other_systems_on_tus) %>%
  arrange(reference, sys_id) %>%
  write_tsv(paste0(tables_dir, "suppl-02ab-defense-system-tus.tsv"))

candidates %>%
  select(reference, tu_id, tu_systems, relative_to_defense_genes, tu_position, tu_n_genes, Geneid, gene_name, product) %>%
  arrange(reference, tu_id, tu_position) %>%
  write_tsv(paste0(tables_dir, "suppl-02ab-defense-tu-non-defense-genes.tsv"))
