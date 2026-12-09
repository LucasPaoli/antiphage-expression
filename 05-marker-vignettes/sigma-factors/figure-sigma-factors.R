# The goal of this script is to test whether defense system expression follows alternative sigma factors, using specific
# gene markers (Reviewer 1, 2c), in the style of the other marker vignettes (0-prep-sigma-factors.R).
#
# This is Suppl. Figure 10, beside the other marker vignettes and before the competing-proxies model of
# Suppl. Figure 11 (05-marker-vignettes/proxies), which reads the RpoS, RpoH and RpoE marker sets that
# 0-prep-sigma-factors.R writes.
# The panels, laid out as two columns, 80 mm and 100 mm, within 180 x 200 mm:
#   a. E. coli, raw: activity of each alternative sigma factor (median CLR of its RegulonDB markers), the Picard-T
#      signal against the E. coli K-12 compendium (PRECISE-1K) as control
#   b. E. coli, AT adjusted: the same after adjusting for the AT-rich profile of the genome, below a
#   c. other species, the right column: sigma factor iModulons (median CLR of their non-defense members), raw and
#      AT adjusted side by side
# a and b are one adjustment each rather than one panel of several columns, so each keeps the full width of the
# correlation axis in an 80 mm column and the adjustment is a heading rather than a rotated strip.
# Three questions per row (00-utilities/utilities.R): coupling, specificity, direction (also against genes of the same
# GC content decile).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

sigma_file = paste0(tables_dir, "suppl-10-sigma-factors.xlsx")   # written by 0-prep-sigma-factors.R

sigma_levels = c("RpoS", "RpoH", "RpoE", "RpoN", "FliA", "FecI")

# Load input data -----

markers = read_result_table(sigma_file, "markers")
sigma_activity = read_result_table(sigma_file, "sigma_activity") %>% mutate(across(c(corr, background_median_abs, ends_with("percentile")), as_number)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
imodulon_corr = read_result_table(sigma_file, "imodulon_corr") %>% mutate(across(c(corr, background_median_abs, ends_with("percentile")), as_number)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
sigma_control = read_result_table(sigma_file, "sigma_control") %>% mutate(corr = as_number(corr)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method

assertthat::assert_that(all(imodulon_corr$genome %in% names(sp_names)))

# Process the input data -----

markers %>% group_by(sigma_factor) %>% summarize(n_markers = n(), found_in_all = sum(n_genomes == max(n_genomes)))

# The three questions: E. coli sigma factor activities (Picard-T signal and explanation, PRECISE-1K control)
sigma_activity %>% mutate(source = source_label(dataset, genome)) %>%
  summarise_coupling(sigma_factor, source, adjustment) %>%
  arrange(factor(sigma_factor, levels = sigma_levels), desc(source), factor(adjustment, levels = adjustment_levels)) %>% print(n = 60, width = 250)

# Other species: all sigma factor iModulons together, and each
summarise_coupling(imodulon_corr, adjustment) %>% print(width = 250)
summarise_coupling(imodulon_corr, genome, set_name, adjustment) %>% filter(adjustment == "raw") %>% arrange(desc(median_abs_percentile)) %>% print(n = 40, width = 250)

# Generate the plots -----

present = intersect(sigma_levels, unique(sigma_activity$sigma_factor))   # sigma factors with markers in the data
ecoli_activity = sigma_activity %>% mutate(sigma_factor = factor(sigma_factor, levels = present))
ecoli_control = sigma_control %>% filter(source == "RegulonDB markers") %>%
  mutate(sigma_factor = factor(marker, levels = present))
ecoli_panel = function(adjustment)   # one adjustment each, so a and b stack in the left column
  plot_coupling(ecoli_activity, ecoli_control, "Correlation to the sigma factor activity (median CLR of its RegulonDB markers)",
                facet_rows = "sigma_factor", adjustments = adjustment)
panel_a = ecoli_panel("raw")
panel_b = ecoli_panel("AT adjusted")

panel_c = plot_coupling(imodulon_corr %>% mutate(row = paste0(sp_names[genome], ": ", set_name)),
                        sigma_control %>% filter(source == "sigma iModulon") %>% mutate(row = paste0(sp_names[genome], ": ", marker)),
                        "Correlation to the sigma factor iModulon", rows = "row", adjustments = c("raw", "AT adjusted"))

saveRDS(list(a = panel_a, b = panel_b, c = panel_c), paste0(panels_dir, "panels-sigma-factors.rds"))   # Suppl. Figure 10

composite = ((panel_a / panel_b / plot_spacer()) | panel_c) + plot_layout(widths = c(80, 100))   # the two columns
ggsave(paste0(qc_dir, "sigma-factors.pdf"), composite, height = 150, width = 180, unit = "mm")
