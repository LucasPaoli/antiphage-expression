# The goal of this script is to redo the Picard-T panels of Figure 2 on expression level and dynamic range, on the
# condition means of the revision (replicate runs averaged, 01-picardt-correlations.R; replicate runs are not
# independent samples, and the max - min over runs counts replicate noise as variability):
#   a. BW25113: genes ranked by median CLR across conditions (+/- SD across conditions), reference gene sets and
#      defense genes highlighted, defense systems named (BW25113 is the K-12 strain of Figure 3i, m)
#   d. 15 strains: rank of the reference gene sets and of the defense genes (one value per gene and strain)
#   f. dynamic range (max - min CLR across conditions) of the defense genes against the other genes of their strain,
#      one row per strain: the other genes as a grey bar (median, interquartile range), defense genes as points;
#      share of defense genes above their strain's median (50% for genes like the others), binomial test. Genes, not
#      systems: defense genes are studied by themselves until the TU panels (f-h of the composite).
# CLR are computed on DESeq2 VST counts (data-process-transcripto.R of the paper), which limits the variance of lowly
# expressed genes. Panels a and d share the rank axis with the iModulons panel e (04-imodulons/figure-imodulons.R),
# and f shares the dynamic range axis with g.
#
# Output: 08-figures/main-02abc-picardt-expression.xlsx (gene_summary, reference_sets, dynamic_range, dynamic_range_strains) and
# 08-figures/panels-figure-2-picardt.rds (panels a, d and f: A, B and C of Figure 2, 00-utilities/figure-panels.R)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

tables_file = paste0(tables_dir, "main-02abc-picardt-expression.xlsx")

example_strain = "BW25113"
reference_set_colors = c("Ribosomal proteins" = "#FDB8C1", "ftsYEX operon" = "#C29037", "Lac operon" = "#48714E", "Defense proteins" = "#0F3C5F")   # as the paper

rank_axis = scale_x_reverse(limits = c(100, 0), breaks = c(100, 75, 50, 25, 0), expand = c(0, 0))   # top % (0 = most expressed), as panel e

# Load input data -----

condition_clr = read_tsv(condition_clr_table, show_col_types = FALSE)
gene_names = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T") %>% select(reference = genome, Geneid, gene_name)
defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, Geneid, defense_system, defense_type, defense_subtype)
lac_genes = read_curated(ss = suppl_table_2_ss, sheet = "Lac Operons", col_types = "c") %>% filter(Gene %in% c("lacA", "lacZ", "lacY")) %>% pull(Geneid)

# Sanity checks
assertthat::assert_that(example_strain %in% condition_clr$reference)
assertthat::assert_that(mean(defenses$Geneid %in% condition_clr$Geneid) > 0.9, msg = "Well, most defense genes are not in the condition table")

# Process the input data -----

# One row per gene and strain: median and SD of the condition means, dynamic range, rank (top %: 0 = most expressed)
#
# The rank is the rank of the gene's median CLR among the genes of its strain, and not the median of its rank in each
# condition (condition_rank, 00-utilities/expression.R, which Figure 5A draws the spread of). This panel plots that
# rank against the same median CLR, so the two have to be the one ordering: a median of per-condition ranks is not,
# and the cloud came out scattered vertically where the panel is meant to read as a single sorted curve.
gene_summary = condition_clr %>%
  group_by(reference, Geneid) %>%
  summarize(median_clr = median(clr), sd_clr = sd(clr), log2fc = max(clr) - min(clr), n_conditions = n(), .groups = "drop") %>%
  group_by(reference) %>%
  mutate(top_percent = 100 * (1 - rank(median_clr, ties.method = "first") / n())) %>%
  ungroup() %>%
  left_join(gene_names, by = c("reference", "Geneid")) %>%
  left_join(defenses, by = c("reference", "Geneid")) %>%
  mutate(reference_set = case_when(!is.na(defense_system) ~ "Defense proteins",
                                   grepl("^rps|^rpl", gene_name) ~ "Ribosomal proteins",
                                   grepl("^fts[YEX]$", gene_name) ~ "ftsYEX operon",
                                   Geneid %in% lac_genes ~ "Lac operon"),
         reference_set = factor(reference_set, levels = names(reference_set_colors)))
message(sprintf("%d genes of %d strains, %d conditions each on median", nrow(gene_summary),
                n_distinct(gene_summary$reference), median(gene_summary$n_conditions)))

reference_sets = gene_summary %>%
  filter(!is.na(reference_set)) %>%
  group_by(reference_set) %>%
  summarize(n_genes = n(), n_strains = n_distinct(reference), median_top_percent = median(top_percent), median_clr = median(median_clr),
            median_log2fc = median(log2fc), .groups = "drop")
reference_sets

# Dynamic range, defense genes vs the other genes of their strain (00-utilities)
dynamic_range = dynamic_range_rows(gene_summary %>% transmute(stratum = reference, defense = !is.na(defense_system),
                                                              category = defense_category(defense_type), log2fc))
dynamic_range$test
dynamic_range$per_stratum %>% left_join(dynamic_range$background, by = "stratum") %>% arrange(median) %>% print(n = 20)

# Generate the plots -----

example = gene_summary %>% filter(reference == example_strain)
example_systems = example %>%   # one label per defense system, at the middle of its genes
  filter(!is.na(defense_system)) %>%
  group_by(defense_system, defense_subtype) %>%
  summarize(top_percent = median(top_percent), median_clr = median(median_clr), .groups = "drop") %>%
  mutate(label = short_subtype(defense_subtype))   # 00-utilities
label_layer = if (requireNamespace("ggrepel", quietly = TRUE)) {
  ggrepel::geom_text_repel(aes(x = top_percent, y = median_clr, label = label), data = example_systems, size = 1.8, color = "#0F3C5F",
                           segment.size = 0.15, min.segment.length = 0, box.padding = 0.3, nudge_y = -4, max.overlaps = Inf, seed = 1)
} else {
  geom_text(aes(x = top_percent, y = median_clr - 2, label = label), data = example_systems, size = 1.8, color = "#0F3C5F", check_overlap = TRUE)
}

panel_a = example %>%
  arrange(!is.na(reference_set)) %>%
  ggplot(aes(x = top_percent)) +
  geom_segment(aes(xend = top_percent, y = median_clr - sd_clr, yend = median_clr + sd_clr), linewidth = 0.1, alpha = .5, color = "lightgrey",
               data = . %>% filter(is.na(reference_set))) +
  geom_point(aes(y = median_clr), size = 0.3, color = "grey", data = . %>% filter(is.na(reference_set))) +
  geom_segment(aes(xend = top_percent, y = median_clr - sd_clr, yend = median_clr + sd_clr, color = reference_set), linewidth = 0.2,
               data = . %>% filter(!is.na(reference_set))) +
  geom_point(aes(y = median_clr, color = reference_set), size = 0.4, data = . %>% filter(!is.na(reference_set))) +
  label_layer +
  rank_axis +
  scale_color_manual(values = reference_set_colors, guide = "none") +
  xlab("Genes ranked by median expression (top %)") +
  ylab("Median CLR across conditions\n(± SD)") +
  ggtitle(paste0("Escherichia coli ", example_strain)) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), text = element_text(size = 6), plot.title = element_text(size = 6, hjust = 0, face = "italic"))

panel_d = gene_summary %>%
  filter(!is.na(reference_set)) %>%
  mutate(reference_set = fct_rev(reference_set)) %>%
  ggplot() +
  geom_boxplot(aes(x = top_percent, y = reference_set, fill = reference_set, color = reference_set), alpha = .3, outlier.shape = NA, linewidth = 0.3) +
  rank_axis +
  scale_color_manual(values = reference_set_colors, guide = "none") +
  scale_fill_manual(values = reference_set_colors, guide = "none") +
  xlab("Ranked expression (top %)") +
  ggtitle(paste0("Picard-T (", n_distinct(gene_summary$reference), " strains)")) +
  theme_minimal() +
  theme(axis.title.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), text = element_text(size = 6),
        plot.title = element_text(size = 6, hjust = 0))

panel_f = plot_dynamic_range_rows(dynamic_range) +   # rows by the median of the other genes (00-utilities)
  ggtitle(paste0("Picard-T (", n_distinct(gene_summary$reference), " strains)")) + theme(plot.title = element_text(size = 6, hjust = 0))

# The panels as Figure 2 shows them -----

# A, B and C sit above the iModulons panels of the same kind (D and E, 04-imodulons/figure-imodulons.R), which carry
# the shared axes: these three drop their x axis
figure_2_theme = theme(axis.title.x = element_blank(), axis.text.x = element_blank(),   # no x axis, and the legend of
                       legend.position = "bottom")                                     # every panel of Figure 2 below it
panel_a = panel_a + figure_2_theme
panel_d = panel_d + figure_2_theme
panel_f = panel_f + figure_2_theme

ggsave(paste0(qc_dir, "picardt-expression.pdf"), patchwork::wrap_plots(panel_a, panel_d, panel_f, ncol = 1, heights = c(1.4, 0.8, 1)),
       height = 130, width = 90, unit = "mm")
saveRDS(list(a = panel_a, d = panel_d, f = panel_f), paste0(panels_dir, "panels-figure-2-picardt.rds"))   # for figure-2.R

# Write the tables -----

tables = list(gene_summary = gene_summary, reference_sets = reference_sets, dynamic_range = dynamic_range$test,
              dynamic_range_strains = dynamic_range$per_stratum %>% left_join(dynamic_range$background, by = "stratum"))
map_int(tables, nrow)
writexl::write_xlsx(tables, tables_file)   # one sheet per table
