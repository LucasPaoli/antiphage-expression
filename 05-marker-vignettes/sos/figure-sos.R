# The goal of this script is to show how defense system expression follows the SOS response (Reviewer 1, 2a; revised
# Figure 3m, supplementary; 0-prep-sos.R): median correlation of each defense system with the tightly regulated LexA
# targets (lexA, sulA, umuDC, recN). Reading order: the raw Picard-T signal (top left), what AT richness
# explain (left to right), and whether it holds with more samples (E. coli K-12 compendium) and in other species (top to
# bottom). Three questions per row (00-utilities/utilities.R): coupling, specificity, direction (also against genes of
# the same GC content decile). Right: one example system against the markers, condition means +/- SD of the runs.
# Bottom row, the SOS induction experiment (causation; 01-data-preprocessing/04-sos-experiment.R): log2 FC of the
# LexA regulon (left: was the SOS response induced?) and of the defense systems against all genes (right: DE calls of
# Figure 3g; |log2 FC| of defense genes vs other genes), per strain and contrast. Sequencing QC of the experiment: figure-sos-qc.R (its own supplementary figure).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

sos_file = paste0(tables_dir, "suppl-07-sos.xlsx")   # written by 0-prep-sos.R

# Load input data -----

sos_markers = read_result_table(sos_file, "sos_markers")
sos = read_result_table(sos_file, "sos") %>% mutate(across(c(corr, background_median_abs, ends_with("percentile")), as_number)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
sos_control = read_result_table(sos_file, "sos_control") %>% mutate(corr = as_number(corr)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
sos_example = read_result_table(sos_file, "sos_example")
experiment_markers = read_result_table(sos_file, "sos_experiment_markers")
experiment_genes = read_result_table(sos_file, "sos_experiment_genes")
experiment_systems = read_result_table(sos_file, "sos_experiment_systems")
experiment_tests = read_result_table(sos_file, "sos_experiment_tests")

assertthat::assert_that(all(sos$genome[sos$dataset == "iModulons"] %in% names(sp_names)))

# Process the input data -----

sos_markers %>% count(dataset, genome, name = "n_markers") %>% print(n = 30)

# The three questions: Picard-T (signal and explanation), E. coli K-12 compendium and other species (controls)
sos %>% mutate(source = source_label(dataset, genome)) %>%
  summarise_coupling(source = ifelse(dataset == "iModulons" & genome != "ecoli", "other species", source), adjustment) %>%
  arrange(desc(source), factor(adjustment, levels = adjustment_levels)) %>% print(width = 250)
sos %>% filter(dataset == "iModulons") %>% summarise_coupling(genome, adjustment) %>% print(n = 30, width = 250)

# Defense systems beyond the 95th percentile (specificity)
sos %>% filter(abs_percentile > 95) %>%
  select(dataset, adjustment, genome, defense_system, defense_type, corr, abs_percentile, gc_matched_percentile) %>%
  arrange(dataset, factor(adjustment, levels = adjustment_levels), desc(abs(corr))) %>% print(n = 50)

# SOS induction experiment: DE defense systems against the share of DE genes
experiment_tests %>% arrange(reference, contrast) %>% print(n = 40, width = 250)

# Generate the plots -----

top = plot_coupling(sos, sos_control, "Correlation to SOS markers (median r across lexA, sulA, umuD, umuC, recN)") +
  plot_vignette_example(sos_example, "SOS markers (median CLR)") +   # 00-utilities
  plot_layout(widths = c(3.2, 1))

# SOS induction experiment: one row per strain and contrast
contrast_rows = experiment_genes %>% distinct(reference, contrast) %>%
  mutate(contrast = factor(contrast, levels = sos_contrasts$contrast)) %>% arrange(desc(contrast), desc(reference)) %>%
  mutate(row = paste0(reference, ": ", sos_contrasts$label[match(contrast, sos_contrasts$contrast)]))
row_of = function(x) factor(contrast_rows$row[match(paste(x$reference, x$contrast), paste(contrast_rows$reference, contrast_rows$contrast))], levels = contrast_rows$row)
status_colours = c("up" = "#B2182B", "down" = "#2166AC", "not DE" = "grey60")
experiment_theme = theme_minimal() +
  theme(text = element_text(size = 6), plot.title = element_text(size = 6, face = "bold"), panel.grid.minor = element_blank(),
        axis.title.y = element_blank(), legend.key.size = unit(3, "mm"))

fc_cap = 4   # colour scale of the LexA regulon capped at +/- fc_cap (recA from a plasmid: +7.6); the tiles give the values
p_markers = experiment_markers %>%
  mutate(row = row_of(.), gene_name = fct_reorder(gene_name, marker_order)) %>%
  ggplot(aes(x = gene_name, y = row)) +
  geom_tile(aes(fill = log2fc), colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%s", log2fc, ifelse(status == "not DE", "", "*"))), size = 4.5 / .pt) +
  scale_fill_gradient2(low = status_colours[["down"]], high = status_colours[["up"]], limits = c(-fc_cap, fc_cap),
                       oob = scales::squish, name = "log2 FC") +
  scale_y_discrete(drop = FALSE) +
  ggtitle("LexA regulon (log2 FC; *: DE)") + xlab(NULL) +
  experiment_theme + theme(axis.text.x = element_text(face = "italic"), panel.grid.major = element_blank())

x_limit = 3   # the systems panel shows log2 FC within +/- x_limit (a few genes reach +/- 8 and flatten the distributions)
labels = experiment_tests %>%
  mutate(label = sprintf("DE: %d up, %d down / %d systems; median |log2 FC| defense %.2f vs other genes %.2f (p %s)",
                         n_up, n_down, n_systems, median_abs_log2fc_defense, median_abs_log2fc_other, format.pval(p_adjusted, digits = 1)),
         row = row_of(.),
         x = -x_limit)   # a column, and not x_limit in aes(): the panel is saved and drawn in another session
p_systems = ggplot(mapping = aes(y = row)) +
  geom_violin(aes(x = log2fc), fill = "grey90", colour = NA, scale = "width", width = 0.55, data = experiment_genes %>% filter(!is.na(log2fc)) %>% mutate(row = row_of(.))) +
  geom_vline(xintercept = c(-de_log2fc_threshold, de_log2fc_threshold), linewidth = 0.2, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey60") +
  geom_jitter(aes(x = log2fc_shown, colour = status), height = 0.1, width = 0, size = 0.6,
              data = experiment_systems %>% mutate(row = row_of(.), log2fc_shown = pmax(pmin(log2fc, x_limit), -x_limit))) +
  geom_text(aes(x = x, label = label), hjust = 0, size = 4 / .pt, colour = "grey30", position = position_nudge(y = 0.38), data = labels) +
  scale_colour_manual(values = status_colours, name = "Defense system") +
  scale_y_discrete(drop = FALSE) +
  coord_cartesian(xlim = c(-x_limit, x_limit), clip = "off") +
  ggtitle("Defense systems (points: median of their genes) and all genes (grey)") + xlab("log2 FC") +
  experiment_theme + theme(axis.text.y = element_blank())

bottom = p_markers + p_systems + plot_layout(widths = c(1, 1.6))
panel_sos = top / bottom + plot_layout(heights = c(70, 12 + 6 * nrow(contrast_rows)))
panel_sos

# Save the panel for 00-utilities/figure-panels.R (Suppl. Figure 7) -----

saveRDS(list(sos = panel_sos), paste0(panels_dir, "panels-sos.rds"))
