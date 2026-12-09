# The goal of this script is to show how defense system expression follows growth (Figure 3i of the paper, redone as a
# self-standing supplementary figure; 0-prep-growth.R). Reading order: the raw Picard-T signal (top left), what AT
# richness explains (left to right), and whether it holds with more samples (E. coli K-12 compendium) and in
# other species (top to bottom). Three questions per row (00-utilities/utilities.R): coupling (|r| of the systems vs
# the genes), specificity (|r| percentile; 50 = like any gene), direction (signed percentile, and against genes of the
# same GC content decile). Right: one example system against the markers, condition means +/- SD of the runs.

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

growth_file = paste0(tables_dir, "suppl-08-growth.xlsx")   # written by 0-prep-growth.R

# Load input data -----

growth_markers = read_result_table(growth_file, "growth_markers")
growth = read_result_table(growth_file, "growth") %>% mutate(across(c(corr, background_median_abs, ends_with("percentile")), as_number)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
growth_control = read_result_table(growth_file, "growth_control") %>% mutate(corr = as_number(corr)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
growth_example = read_result_table(growth_file, "growth_example")

assertthat::assert_that(all(growth$genome[growth$dataset == "iModulons"] %in% names(sp_names)))

# Process the input data -----

growth_markers %>% count(dataset, genome, name = "n_markers") %>% print(n = 30)

# The three questions: Picard-T (signal and explanation), E. coli K-12 compendium and other species (controls)
growth %>% mutate(source = source_label(dataset, genome)) %>%
  summarise_coupling(source = ifelse(dataset == "iModulons" & genome != "ecoli", "other species", source), adjustment) %>%
  arrange(desc(source), factor(adjustment, levels = adjustment_levels)) %>% print(width = 250)
growth %>% filter(dataset == "iModulons") %>% summarise_coupling(genome, adjustment) %>% print(n = 30, width = 250)

# Defense systems beyond the 95th percentile (specificity)
growth %>% filter(abs_percentile > 95) %>%
  select(dataset, adjustment, genome, defense_system, defense_type, corr, abs_percentile, gc_matched_percentile) %>%
  arrange(dataset, factor(adjustment, levels = adjustment_levels), desc(abs(corr))) %>% print(n = 50)

# Generate the plots -----

panel_growth = plot_coupling(growth, growth_control, "Correlation to growth markers (median CLR of the Figure 3i markers)") +
  plot_vignette_example(growth_example, "Growth markers (median CLR)") +   # 00-utilities
  plot_layout(widths = c(3.2, 1))

panel_growth

# Save the panel for 00-utilities/figure-panels.R (Suppl. Figure 8) -----

saveRDS(list(growth = panel_growth), paste0(panels_dir, "panels-growth.rds"))
