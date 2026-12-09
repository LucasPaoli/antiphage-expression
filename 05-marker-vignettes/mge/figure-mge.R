# The goal of this script is to show how defense system expression follows mobile genetic elements (Figures 3k, 3l and
# Suppl. Figure 8 of the paper, consolidated as a self-standing supplementary figure; 0-prep-mge.R): prophages
# (structural genes), transposases (per IS family) and plasmids (conjugation genes). Reading order: the raw Picard-T
# signal (top left), what AT richness explains (left to right), and whether it holds with more samples
# (E. coli K-12 compendium) and in other species (top to bottom). Three questions per row (00-utilities/utilities.R):
# coupling, specificity, direction (also against genes of the same GC content decile). Systems that lie in the element
# they are compared with are drawn in black and left out of the tests (shared copy number and induction).
# Right: one example per element class (a system outside the element against it), condition means +/- SD of the runs.
# Outputs (05-marker-vignettes/mge/): panels-mge.rds, the supplementary panel (00-utilities/figure-panels.R draws it), and
# qc/mge-element-expression.pdf, the median CLR of the marker genes of each Picard-T prophage and plasmid.

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

mge_file = paste0(tables_dir, "suppl-09-mge.xlsx")   # written by 0-prep-mge.R

class_labels = c("prophage" = "Prophages\n(structural genes)", "transposase" = "Transposases\n(per family)", "plasmid" = "Plasmids\n(conjugation genes)")

# Load input data -----

mge_elements = read_result_table(mge_file, "mge_elements")
mge = read_result_table(mge_file, "mge") %>%
  mutate(across(c(corr, background_median_abs, ends_with("percentile")), as_number), system_in_element = as.logical(system_in_element)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
mge_control = read_result_table(mge_file, "mge_control") %>% mutate(corr = as_number(corr)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
mge_examples = read_result_table(mge_file, "mge_examples")
mge_expression = read_result_table(mge_file, "mge_expression") %>% mutate(clr = as_number(clr))

assertthat::assert_that(all(mge$genome[mge$dataset == "iModulons"] %in% names(sp_names)))

# Process the input data -----

# Elements with marker genes, per genome
mge_elements %>% filter(n_marker_genes > 0) %>% count(dataset, genome, element_class) %>% spread(element_class, n, fill = 0) %>% print(n = 30)

# The three questions, systems outside the element: Picard-T (signal and explanation), E. coli K-12 compendium and other
# species (controls). Pairs are not independent (each system is tested against every element of its genome).
mge %>% filter(!system_in_element %in% TRUE) %>% mutate(source = source_label(dataset, genome)) %>%
  summarise_coupling(element_class, source = ifelse(dataset == "iModulons" & genome != "ecoli", "other species", source), adjustment) %>%
  arrange(element_class, desc(source), factor(adjustment, levels = adjustment_levels)) %>% print(n = 40, width = 250)

# Systems in the element they are compared with
mge %>% filter(system_in_element %in% TRUE) %>% summarise_coupling(dataset, element_class, adjustment) %>% print(n = 30, width = 250)
mge %>% filter(system_in_element %in% TRUE, adjustment == "raw") %>%
  select(dataset, genome, element_class, element, defense_system, corr, abs_percentile, gc_matched_percentile) %>% arrange(desc(corr)) %>% print(n = 40)

# Transposase families: median r with the defense systems, as in Figure 3l (IS30 in the paper)
mge %>% filter(element_class == "transposase", adjustment == "raw") %>%
  group_by(dataset, element) %>%
  summarize(n_genomes = n_distinct(genome), n_pairs = n(), median_corr = median(corr), median_abs_percentile = median(abs_percentile), .groups = "drop") %>%
  filter(n_pairs >= 10) %>% arrange(dataset, desc(median_abs_percentile)) %>% print(n = 30)

# Generate the plots -----

example_panels = map(intersect(c("prophage", "transposase"), unique(mge_examples$element_class)),
                     ~ plot_vignette_example(mge_examples %>% filter(element_class == .x),   # 00-utilities
                                             paste(str_remove(class_labels[[.x]], "\n.*"), "(median CLR)"),
                                             detail = str_trunc(str_remove(mge_examples$marker[mge_examples$element_class == .x][1], "^[a-z]+ \\| "), 28)))
panel_mge = plot_coupling(mge %>% mutate(element_class = factor(class_labels[element_class], levels = class_labels)),
              mge_control %>% mutate(element_class = factor(class_labels[element_class], levels = class_labels)),
              "Correlation to the element (median CLR of its marker genes)", facet_rows = "element_class", highlight = "system_in_element") +
  wrap_plots(example_panels, ncol = 1) +
  plot_layout(widths = c(3.2, 1))

panel_mge

# Expression of the elements (Suppl. Figure 8 of the paper): one box per element (its marker genes' median CLR across
# conditions), strains as rows; CLR 0 = the geometric mean of the strain's genes
mge_expression %>% group_by(element_class, genome, element) %>%
  summarize(n_conditions = n(), median_clr = median(clr), max_clr = max(clr), .groups = "drop") %>%
  arrange(desc(max_clr)) %>% print(n = 20)
element_label = function(element) ifelse(str_detect(element, "\\|provirus_"),
  sprintf("%s: %.0f-%.0f kb", str_remove(element, "\\|provirus.*"),
          as.numeric(str_match(element, "provirus_([0-9]+)_")[, 2]) / 1000, as.numeric(str_match(element, "_([0-9]+)$")[, 2]) / 1000),
  element)
mge_expression %>%
  mutate(element_class = factor(class_labels[element_class], levels = class_labels),
         element = fct_reorder(paste(genome, element_label(element), sep = " | "), clr)) %>%
  ggplot(aes(x = clr, y = element)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_boxplot(outliers = FALSE, linewidth = 0.25) +
  geom_point(size = 0.3, colour = "grey40") +
  facet_grid(genome ~ element_class, scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) str_remove(x, "^[^|]+ \\| ")) +
  xlab("Expression of the element (median CLR of its marker genes, per condition)") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 5.5), panel.grid.minor = element_blank(),
        strip.text.y = element_text(angle = 0, face = "bold"), strip.text.x = element_text(face = "bold"))

ggsave(paste0(qc_dir, "mge-element-expression.pdf"), height = 220, width = 150, unit = "mm")

# Save the panel for 00-utilities/figure-panels.R (Suppl. Figure 9) -----

saveRDS(list(mge = panel_mge), paste0(panels_dir, "panels-mge.rds"))
