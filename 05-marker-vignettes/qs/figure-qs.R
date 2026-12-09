# The goal of this script is to show how defense system expression follows quorum sensing (Reviewer 1, 2b; Figure 3j
# of the paper, redone as a self-standing supplementary figure; 0-prep-qs.R). Reading order: the raw Picard-T signal
# (top left), what AT richness explains (left to right), and whether it holds in the species with
# canonical AHL / PQS systems (top to bottom). Three questions per row (00-utilities/utilities.R): coupling, specificity,
# direction (also against genes of the same GC content decile).
# Right: one example system against the markers, condition means +/- SD of the runs.

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

qs_file = paste0(tables_dir, "suppl-06-qs.xlsx")   # written by 0-prep-qs.R

# Load input data -----

qs_markers = read_result_table(qs_file, "qs_markers")
qs = read_result_table(qs_file, "qs") %>% mutate(across(c(corr, background_median_abs, ends_with("percentile")), as_number)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
qs_control = read_result_table(qs_file, "qs_control") %>% mutate(corr = as_number(corr)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
qs_example = read_result_table(qs_file, "qs_example")

assertthat::assert_that(all(qs$genome[qs$dataset == "iModulons"] %in% names(sp_names)))

# Process the input data -----

qs_markers %>% count(dataset, genome, name = "n_markers") %>% print(n = 30)

# The three questions: Picard-T (signal and explanation), E. coli K-12 compendium and other species (controls)
qs %>% mutate(source = source_label(dataset, genome)) %>%
  summarise_coupling(source = ifelse(dataset == "iModulons" & genome != "ecoli", "other species", source), adjustment) %>%
  arrange(desc(source), factor(adjustment, levels = adjustment_levels)) %>% print(width = 250)
qs %>% filter(dataset == "iModulons") %>% summarise_coupling(genome, adjustment) %>% print(n = 30, width = 250)

# Defense systems beyond the 95th percentile (specificity)
qs %>% filter(abs_percentile > 95) %>%
  select(dataset, adjustment, genome, defense_system, defense_type, corr, abs_percentile, gc_matched_percentile) %>%
  arrange(dataset, factor(adjustment, levels = adjustment_levels), desc(abs(corr))) %>% print(n = 50)

# Generate the plots -----

panel_qs = plot_coupling(qs, qs_control, "Correlation to QS markers (Picard-T: lsr genes; other species: autoinducer synthases)") +
  plot_vignette_example(qs_example, "QS markers (median CLR)") +   # 00-utilities
  plot_layout(widths = c(3.2, 1))

panel_qs

# Save the panel for 00-utilities/figure-panels.R (Suppl. Figure 6) -----

saveRDS(list(qs = panel_qs), paste0(panels_dir, "panels-qs.rds"))
