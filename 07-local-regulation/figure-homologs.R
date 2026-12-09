# The goal of this script is to draw Suppl. Figure 16, the same defense systems across strains (Figure 4a-d of
# the preprint; 0-prep-homologs.R): is the expression of a defense system conserved when another strain carries it?
#   a. correlation between the systems of two strains, by relationship (similar systems, same subtype, same type,
#      different types), one point per pair; pairwise Wilcoxon tests (BH), pairs not independent (a system is in many)
#   b. similar systems and systems of the same subtype, per subtype (subtypes with at least min_subtype_pairs pairs)
#   c, d. two examples: one point per condition (medium and phase), mean +/- SD of the replicate runs on both axes
#      (raw CLR), with the correlation of the shown option and the nucleotide identity
# Shown option: homolog_method (Spearman) and homolog_adjustment (AT adjusted), as Figure 4; all options in the table.

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

homologs_file = paste0(tables_dir, "suppl-16-homologs.xlsx")   # written by 0-prep-homologs.R

homolog_method = figure4_method           # as Figure 4 (00-utilities)
homolog_adjustment = figure4_adjustment
min_subtype_pairs = 3                 # panel b: subtypes with at least this many pairs

# Load input data -----

homolog_pairs = read_result_table(homologs_file, "homolog_pairs") %>% mutate(across(c(corr, n_conditions, identity), as_number))
homolog_examples = read_result_table(homologs_file, "homolog_examples") %>% mutate(across(c(x, x_sd, y, y_sd, identity), as_number))
relationship_levels = homolog_pairs %>% distinct(relationship) %>% pull() %>%
  { c(sort(grep("^Similar", ., value = TRUE)), intersect(c("Same subtype", "Same type", "Different types"), .)) }
symbol = c("pearson" = "r", "spearman" = "rho")[[homolog_method]]
adjustment_label = ifelse(homolog_adjustment == "raw", "", paste0(", ", homolog_adjustment))

# Process the input data -----

shown = homolog_pairs %>% filter(method == homolog_method, adjustment == homolog_adjustment, !is.na(corr)) %>%
  mutate(relationship = factor(relationship, levels = rev(relationship_levels)))

# Every option: median r per relationship
homolog_pairs %>% group_by(method, adjustment, relationship) %>%
  summarize(n_pairs = n(), median_r = round(median(corr, na.rm = TRUE), 2), .groups = "drop") %>%
  pivot_wider(names_from = relationship, values_from = c(median_r, n_pairs)) %>% print(width = 250)

# Shown option: pairwise Wilcoxon between relationships (pairs are not independent: a system enters many pairs)
pairwise.wilcox.test(shown$corr, shown$relationship, p.adjust.method = "BH") %>% print()

# Per subtype: similar systems and systems of the same subtype
subtypes = shown %>% filter(defense_subtype_1 == defense_subtype_2) %>%
  group_by(defense_subtype_1) %>% filter(n() >= min_subtype_pairs) %>% ungroup() %>%
  mutate(subtype = fct_reorder(defense_subtype_1, corr, .fun = median))
subtypes %>% group_by(subtype) %>% summarize(n_pairs = n(), median_r = round(median(corr), 2), median_identity = median(identity, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(median_r)) %>% print(n = 50)

# Generate the plots -----

theme_homologs = theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
xlab_r = paste0(str_to_title(homolog_method), " ", symbol, " between the two strains' systems (conditions", adjustment_label, ")")

panel_a = shown %>%
  ggplot(aes(x = corr, y = relationship)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.2) +
  geom_violin(colour = "grey60", fill = NA, scale = "width") +
  geom_boxplot(width = 0.2, outliers = FALSE, linewidth = 0.25) +
  geom_text(aes(x = 1.08, label = n), size = 5 / .pt, hjust = 0, data = shown %>% count(relationship)) +
  scale_x_continuous(limits = c(-1, 1.2), breaks = c(-1, -0.5, 0, 0.5, 1)) +
  xlab(xlab_r) + ggtitle("Systems of two strains") +
  theme_homologs

panel_b = subtypes %>%
  ggplot(aes(x = corr, y = subtype)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.2) +
  geom_boxplot(width = 0.5, outliers = FALSE, linewidth = 0.25) +
  geom_jitter(aes(colour = str_starts(relationship, "Similar")), height = 0.15, width = 0, size = 0.5) +
  scale_colour_manual(values = c("TRUE" = "black", "FALSE" = "grey60"), labels = c("TRUE" = paste0("> ", "identity threshold"), "FALSE" = "same subtype"),
                      name = NULL, guide = "none") +
  scale_x_continuous(limits = c(-1, 1)) +
  xlab(xlab_r) + ggtitle("Same subtype (black: similar systems)") +
  theme_homologs

example_panel = function(e){
  ex = homolog_examples %>% filter(example == e)
  if (nrow(ex) == 0) return(plot_spacer())
  short = function(x) paste0(str_remove(x, "-contig.*"), " ", str_remove(str_remove(x, "^.*contig_[0-9]+_"), "_[0-9]+$"))
  plot_example(ex, paste(short(ex$defense_system_1[1]), "(median CLR)"), paste(short(ex$defense_system_2[1]), "(median CLR)"),   # 00-utilities
               subtitle = sprintf("%s %s: %s (n = %d); identity %s", str_to_title(homolog_method), symbol, ex$corr_label[1], nrow(ex),
                                  ifelse(is.na(ex$identity[1]), "n.a.", sprintf("%.1f%%", ex$identity[1]))),
               method = homolog_method)
}

panel_c = example_panel("conserved")
panel_d = example_panel("not_conserved")

(panel_a | panel_b) / (panel_c | panel_d) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 8, face = "bold"))

ggsave(paste0(qc_dir, "homologous-systems.pdf"), height = 130, width = 180, unit = "mm")   # the four together, to read

# Save the panels for 00-utilities/figure-panels.R (Suppl. Figure 16) -----

saveRDS(list(a = panel_a, b = panel_b, c = panel_c, d = panel_d), paste0(panels_dir, "panels-homologs.rds"))
