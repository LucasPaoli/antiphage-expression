# The goal of this script is to draw the Figure 4 supplement of the iModulons compendia (global vs local regulation),
# from the tables of 0-prep-imodulons.R, with the designs of the revised Figure 4:
#   a. island co-regulation per island (as Figure 4a), and in every option ({qc_dir}imodulons-island-coregulation-options.pdf)
#   b. one island (example_im_species): rho between its systems, and the median |rho| of each with the systems elsewhere
#   c. candidate local regulators (as Figure 4c: the margins over the flanking genes and random gene sets)
#   d. defense systems with a local (a known or candidate regulator encoded next to the system) and a global (an iModulon,
#      or a known regulator with a large regulon) regulation, as a Sankey plot (the preprint panel, plus the candidate
#      regulators), and per species. The known regulators of the iModulonDB TRNs are classified in 0-prep-imodulons.R:
#      the TRNs are curated regulons, dominated by global transcription factors, so a known regulator is not by itself
#      evidence of local regulation (rules and thresholds: 00-utilities/regulators.R). This script draws the regulation
#      table of 0-prep-imodulons.R and does not build it: a reviewed copy of that table, saved as
#      main-04i-imodulons-regulation-curated.xlsx in the same folder, is read instead when it exists, so the classes can be
#      curated between the two scripts and a rerun of this figure never overwrites the curation
# Correlations: display_imodulons_samples, display_centring, figure4_method and imodulons_adjustment (all 00-utilities).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)
library(ggalluvial)   # Sankey plot of local and global regulation (as the preprint)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

imodulons_dir = tables_dir   # 00-utilities: where 0-prep-imodulons.R writes its tables
correlations_file = paste0(imodulons_dir, "main-02de-imodulons-correlations.xlsx")   # written by 0-prep-imodulons.R
regulation_file = paste0(imodulons_dir, "main-04i-imodulons-regulation.xlsx")       # written by 0-prep-imodulons.R: the table behind the Sankey
regulation_curated_file = paste0(imodulons_dir, "main-04i-imodulons-regulation-curated.xlsx")   # the reviewed copy, read instead when it exists
regulation_summary_file = paste0(tables_dir, "main-04i-imodulons-regulation-summary.xlsx")      # output: the strata and categories drawn

# Raw, unlike Figure 4: the AT-rich profile stands for H-NS silencing, shown in E. coli (Figure 3); the other species have
# no H-NS, a different silencer (MvaT/MvaU, Lsr2) or none known, and the AT-adjusted values stay in the options tables
island_correlation_method = figure4_method   # as Figure 4a and c (00-utilities); 0-prep-imodulons.R has both
example_im_species = "psyringae"   # the island shown with its systems' correlations (the island of this species with the most systems)

color_palette_chr = c(   # one category per defense system (panel per species)
  "Global and local regulation" = "#3F8C9E",
  "Global regulation only" = "#8C9A6A",
  "Local regulation only" = "#3F647E",
  "Specific regulation only" = "#9DB4C8",
  "None" = "grey85"
)
color_palette_layers = c(   # Sankey strata and flows (flows coloured by the local layer)
  "Known TF, local" = "#3F647E", "Local iModulon" = "#6B8EA6", "Candidate TF" = "#9DB4C8", "No local regulator" = "grey85",
  "Known TF, global" = "#5F7A4E", "Global iModulon" = "#8C9A6A", "No global regulation" = "grey85"
)
stratum_levels = names(color_palette_layers)   # stratum order of the two axes, top to bottom (one scale: the local strata, then the global ones)


# Load input data -----

imodulons_defenses_metadata = read_tsv(file.path(data_dir, "IMODULONS-DEFENSES-SUMMARY.tsv.gz"), show_col_types = FALSE) %>% filter(reference %in% names(sp_names))
system_pairs = read_result_table(correlations_file, "system_pairs") %>% shown_option() %>% filter(adjustment == imodulons_adjustment)
regulators = read_result_table(correlations_file, "regulators") %>% shown_option(method = island_correlation_method) %>%
  filter(adjustment == imodulons_adjustment) %>% mutate(across(c(abs_r_system, sign_system, abs_r_flanking, abs_r_random), as_number))
# The known regulators and the iModulons of each system, and the candidates, are classified in 0-prep-imodulons.R and
# summarized there into the regulation table read below (sheets known_regulators, system_imodulons and candidate_systems
# of correlations_file keep every regulon size, share and distance behind it)

# System pairs: rho as a number (Spearman; corr is Pearson)
system_pairs = system_pairs %>% mutate(across(c(corr, rho), as_number))

# Suppl. (Figure 4a design): island co-regulation in the iModulons compendia -----

# Per bona fide island with 2+ systems: median |rho| between its systems (within island), and the same minus the median
# |rho| of its systems with the other systems of the compendium; one point per island, and the median per species;
# Wilcoxon signed-rank of the difference against 0; the panel: display_imodulons_samples, island_correlation_method,
# each centring (rows; uncentred, project centred, reference centred = the preprint) raw and AT adjusted; every option
# in suppl-12-island-correlation-options.tsv
island_options = read_result_table(correlations_file, "island_pairs")
island_values = function(pairs){
  values = pairs %>%
    select(samples, centring, method, adjustment, reference, island, context, median_abs_r) %>%
    pivot_wider(names_from = context, values_from = median_abs_r) %>%
    transmute(samples, centring, method, adjustment, reference, island, within = `Other system, same island`, difference = within - `Systems elsewhere`)
  bind_rows(values %>% mutate(unit = "Per island"),
            values %>% group_by(samples, centring, method, adjustment, reference) %>%
              summarize(within = median(within), difference = median(difference), .groups = "drop") %>% mutate(unit = "Per species"))
}
island_tests = function(values, by = c("samples", "centring", "method", "adjustment", "unit")) values %>%
  group_by(across(all_of(by))) %>%
  summarize(n = n(), p = if (n() >= 3) wilcox.test(difference, mu = 0, exact = FALSE)$p.value else NA_real_, share_above_0 = mean(difference > 0),
            median_within = median(within), median_difference = median(difference), .groups = "drop")
island_tests(island_values(island_options)) %>%
  mutate(shown = samples == display_imodulons_samples & method == island_correlation_method) %>%
  arrange(samples, centring, method, adjustment, unit) %>%
  write_tsv(paste0(tables_dir, "suppl-12-island-correlation-options.tsv"))
version_levels = as.vector(outer(c("raw", "AT adjusted"), centring_kinds, function(a, c) paste0(c, ",\n", a)))
islands_values = island_values(island_options %>% filter(samples == display_imodulons_samples, method == island_correlation_method)) %>%
  mutate(adjustment = factor(paste0(centring, ",\n", adjustment), levels = version_levels))
islands_tests = island_tests(islands_values, by = c("adjustment", "unit")) %>%
  mutate(label = ifelse(is.na(p), "", sprintf("p = %.2g", p)))
islands_tests
islands_measures = c("within" = "Within island", "difference" = "Within island\nminus elsewhere")
panel_islands = islands_values %>%
  pivot_longer(c(within, difference), names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(islands_measures[measure], levels = islands_measures), unit = factor(unit, levels = c("Per species", "Per island"))) %>%
  ggplot(aes(x = value, y = unit, colour = unit)) +
  geom_vline(aes(xintercept = x), linetype = "dashed", linewidth = 0.2, colour = "grey40",
             data = tibble(measure = factor(islands_measures[["difference"]], levels = islands_measures), x = 0)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3, fill = NA) +
  geom_point(size = 0.7, alpha = 0.8, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_text(aes(x = Inf, y = unit, label = label), size = 1.7, hjust = 1, vjust = -2.2, inherit.aes = FALSE,
            data = islands_tests %>% mutate(measure = factor(islands_measures[["difference"]], levels = islands_measures),
                                            unit = factor(unit, levels = c("Per species", "Per island")))) +
  facet_grid(adjustment ~ measure, scales = "free_x") +
  scale_colour_manual(values = c("Per island" = "#0F3C5F", "Per species" = "#CA8258"), guide = "none") +
  labs(x = "|rho| between defense systems (median)",
       subtitle = paste0("iModulons: ", n_distinct(islands_values$island[islands_values$unit == "Per island"]), " bona fide islands with 2+ systems, ",
                         n_distinct(islands_values$reference), " species; elsewhere: the other systems of the compendium")) +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), plot.subtitle = element_text(size = 5.5),
        strip.text = element_text(size = 6, face = "bold"), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
panel_islands
ggsave(paste0(qc_dir, "imodulons-island-coregulation-options.pdf"), panel_islands, height = 160, width = 90, unit = "mm")

# Suppl. (global vs local): island co-regulation, the shown option -----

# The panel above for display_centring and imodulons_adjustment only (Figure 4a design), for the composite
islands_shown = islands_values %>% filter(adjustment == paste0(display_centring, ",\n", imodulons_adjustment)) %>%
  pivot_longer(c(within, difference), names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(islands_measures[measure], levels = islands_measures), unit = factor(unit, levels = c("Per species", "Per island")))
suppl_islands = islands_shown %>%
  ggplot(aes(x = value, y = unit, colour = unit)) +
  geom_vline(aes(xintercept = x), linetype = "dashed", linewidth = 0.2, colour = "grey40",
             data = tibble(measure = factor(islands_measures[["difference"]], levels = islands_measures), x = 0)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3, fill = NA) +
  geom_point(size = 0.7, alpha = 0.8, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_text(aes(x = Inf, y = unit, label = label), size = 1.7, hjust = 1, vjust = -2.2, inherit.aes = FALSE,
            data = islands_tests %>% filter(adjustment == paste0(display_centring, ",\n", imodulons_adjustment)) %>%
              mutate(measure = factor(islands_measures[["difference"]], levels = islands_measures), unit = factor(unit, levels = c("Per species", "Per island")))) +
  facet_wrap(~ measure, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c("Per island" = "#0F3C5F", "Per species" = "#CA8258"), guide = "none") +
  labs(title = "Island co-regulation",   # as the panel is titled in the paper (Suppl. Figure 12)
       x = "|rho| between defense systems (median)",
       subtitle = paste0(n_distinct(islands_shown$island[islands_shown$unit == "Per island"]), " islands with 2+ systems, ",
                         n_distinct(islands_shown$reference), " species (", display_centring, ", ", imodulons_adjustment, ")")) +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), plot.title = element_text(size = 6),
        plot.subtitle = element_text(size = 5.5), strip.text = element_text(size = 6, face = "bold"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
suppl_islands

# Suppl. (global vs local): the systems of one island (example_im_species) -----

# rho between the island's systems (shown option, imodulons_adjustment), next to the median |rho| of each with the
# systems elsewhere in its compendium: a high rho within the island is island-specific only if it exceeds that baseline
same_island = system_pairs %>% filter(localization == "Same island")
example_im_species = if (example_im_species %in% same_island$reference) example_im_species else (same_island %>% count(reference, sort = TRUE))$reference[1]
example_im_island = same_island %>% filter(reference == example_im_species) %>%
  pivot_longer(c(defense_system_1, defense_system_2), values_to = "system") %>% distinct(island_1, system) %>% count(island_1, sort = TRUE) %>% pull(island_1) %>% first()
example_systems = same_island %>% filter(island_1 == example_im_island) %>% { sort(unique(c(.$defense_system_1, .$defense_system_2))) }
example_tiles = bind_rows(
  same_island %>% filter(island_1 == example_im_island) %>% transmute(row = defense_system_1, column = defense_system_2, value = rho),
  same_island %>% filter(island_1 == example_im_island) %>% transmute(row = defense_system_2, column = defense_system_1, value = rho),   # both halves
  system_pairs %>% filter(reference == example_im_species, xor(defense_system_1 %in% example_systems, defense_system_2 %in% example_systems)) %>%
    transmute(row = ifelse(defense_system_1 %in% example_systems, defense_system_1, defense_system_2), value = abs(rho)) %>%
    group_by(row) %>% summarize(value = median(value), .groups = "drop") %>% mutate(column = "elsewhere")) %>%
  mutate(row = factor(system_label(row), levels = rev(system_label(example_systems))),
         column = factor(ifelse(column == "elsewhere", "Elsewhere\n(median |rho|)", system_label(column)),
                         levels = c(system_label(example_systems), "Elsewhere\n(median |rho|)")))
example_tiles
example_fill = if (requireNamespace("scico", quietly = TRUE)) scico::scale_fill_scico(palette = "vik", limits = c(-1, 1), name = "rho") else
  scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c05621", limits = c(-1, 1), name = "rho")   # as Figure 4b
suppl_example = example_tiles %>%
  ggplot(aes(x = column, y = row, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", value)), size = 1.8) +
  geom_vline(xintercept = length(example_systems) + 0.5, linewidth = 0.3, colour = "grey30") +
  example_fill +
  labs(subtitle = paste0(sp_names[[example_im_species]], ", one island (", display_centring, ", ", imodulons_adjustment, ")")) +
  theme_minimal() +
  theme(axis.title = element_blank(), text = element_text(size = 6), plot.subtitle = element_text(size = 5.5, face = "italic"),
        axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(), legend.key.size = unit(2.5, "mm"))
suppl_example
ggsave(paste0(qc_dir, "imodulons-example-island.pdf"), suppl_example, height = 45, width = 80, unit = "mm")

# Suppl. (global vs local): candidate local regulators, as Figure 4c -----

# One point per regulator x system pair (rules of Figure 4c, 0-prep-imodulons.R): |rho| with the system minus with its
# flanking genes (x) and minus with random gene sets of the system's size (y); fill: rho with the system
im_margins = regulators %>%
  mutate(margin_flanking = abs_r_system - abs_r_flanking, margin_random = abs_r_system - abs_r_random, r_system = abs_r_system * sign_system,
         marker = paste(context, kind, sep = ", "), highlight = FALSE, label = NA_character_) %>%
  filter(!is.na(margin_flanking))
im_margins %>% group_by(context) %>%
  summarize(pairs = n(), regulators = n_distinct(regulator), above_flanking = mean(margin_flanking > 0), above_random = mean(margin_random > 0),
            above_both = mean(margin_flanking > 0 & margin_random > 0), .groups = "drop")
suppl_regulators = plot_regulator_margins(im_margins, "rho", imodulons_adjustment,   # 00-utilities
                                          paste0("Candidate regulators, ", n_distinct(im_margins$reference), " species: one point per regulator x system pair (",
                                                 nrow(im_margins), ")"))
suppl_regulators
ggsave(paste0(qc_dir, "imodulons-candidate-regulators.pdf"), suppl_regulators, height = 80, width = 80, unit = "mm")

# Suppl. (global vs local): defense systems with a local or a global regulation -----

# The TRN of a compendium (iModulonDB) is a curated regulon table, dominated by the global transcription factors of the
# species, so a known regulator is not by itself a local regulator: each known regulator x system pair is classified in
# 0-prep-imodulons.R (00-utilities) as local (encoded within regulator_window_bp of the system), global (elsewhere, with
# a regulon of global_regulon_genes genes or more) or specific (elsewhere, smaller regulon). The iModulons of a system
# are classified the same way, by the size of the component and by where its genes are: a narrow component that is the
# system's own locus (a prophage or defense component) is local evidence, a large one global.
#   local  : a known local regulator, a local iModulon or a candidate regulator (rules of Figure 4c, whether expressed or not)
#   global : a known global regulator, or a global iModulon
# Each axis of the Sankey draws a system once, under the strongest of its evidence in that order: four strata on the
# local axis, three on the global one. A system whose only evidence is a distant regulator of a small regulon, or a
# narrow iModulon that is not at its locus, is in neither layer; it has its own category in the per-species panel.
# Sankey plot of all species (the preprint panel, with the candidate regulators as a local stratum), and one bar per
# species.
# The table of 0-prep-imodulons.R, or the reviewed copy saved next to it (main-04i-imodulons-regulation-curated.xlsx): the
# classes of the TRN regulators and of the iModulons are judgements on curated annotations, so the table can be edited
# between the two scripts and this figure then draws the curated classification. Only the six evidence columns of the
# curated file are read; is_local, is_global, the category and both strata are re-derived from them here (00-utilities,
# the same function that wrote them), so an edited table cannot disagree with itself.
regulation_input = if (file.exists(regulation_curated_file)) regulation_curated_file else regulation_file
message(sprintf("Regulation table: %s%s", basename(regulation_input),
                ifelse(regulation_input == regulation_curated_file, " (curated: the classes below are reviewed, not the rules alone)", "")))
regulation = read_result_table(regulation_input, "regulation") %>%
  mutate(across(c(known_local, known_global, known_specific, im_local, im_global, im_specific, candidate), as.logical),
         across(ends_with(c("_local", "_global", "_specific")) & where(is.character), ~ na_if(.x, "NA"))) %>%
  select(reference, defense_system, known_local, known_global, known_specific, im_local, im_global, im_specific,
         candidate, starts_with("regulators_"), starts_with("imodulons_")) %>%
  regulation_strata() %>%   # 00-utilities
  mutate(species = sp_names[reference], local = factor(local_stratum, levels = stratum_levels),
         global = factor(global_stratum, levels = stratum_levels))
# A curated table is a snapshot: it is not rebuilt when the data or the rules change. Compare it with the systems of
# this run and say so, rather than drawing a figure that silently misses a system or keeps one that no longer exists
regulation_systems = imodulons_defenses_metadata %>% distinct(reference, defense_system) %>% mutate(key = paste(reference, defense_system))
missing_systems = setdiff(regulation_systems$key, paste(regulation$reference, regulation$defense_system))
extra_systems = setdiff(paste(regulation$reference, regulation$defense_system), regulation_systems$key)
if (length(missing_systems) > 0 || length(extra_systems) > 0)
  warning(sprintf("%s is out of date: %d system(s) of this run are missing from it (%s) and %d of its rows are no longer in the data (%s). Rerun 0-prep-imodulons.R and redo the curation.",
                  basename(regulation_input), length(missing_systems), paste(head(missing_systems, 3), collapse = ", "),
                  length(extra_systems), paste(head(extra_systems, 3), collapse = ", ")))
regulation %>% count(category) %>% mutate(share = round(n / sum(n), 2)) %>% print()
regulation %>% count(local, global) %>% mutate(share = round(n / sum(n), 2)) %>% print(n = 20)
sankey_counts = regulation %>% count(local, global)
# The summaries of what is drawn, from the table above (curated or not): the strata of the Sankey and the categories of
# the per-species panel. The regulation table itself is written by 0-prep-imodulons.R and never by this script
write_result_tables(list(sankey = sankey_counts %>% transmute(local = as.character(local), global = as.character(global), systems = n),
                         per_species = regulation %>% count(reference, category) %>%
                           transmute(reference, species = sp_names[reference], category, systems = n)),
                    regulation_summary_file)   # 00-utilities: one sheet per table

stratum_text = c("Known TF, local" = "white", "Local iModulon" = "white", "Known TF, global" = "white", "Global iModulon" = "white")   # light text on the dark strata, black otherwise
# local(): the panel is saved and drawn in another session, where this script's own objects are gone, so the label
# function and the total it divides by are kept in the environment the plot carries with it
suppl_known = local({
  sankey_total = sum(sankey_counts$n)
  stratum_label = function(x, n) paste0(x, "\n", n, " (", round(100 * n / sankey_total), "%)")
  sankey_counts %>%
  ggplot(aes(axis1 = local, axis2 = global, y = n)) +
  geom_alluvium(aes(fill = local), alpha = 0.6, width = 0.35, curve_type = "sigmoid") +
  geom_stratum(aes(fill = after_stat(stratum)), width = 0.35, colour = "white", linewidth = 0.3) +
  geom_text(stat = "stratum", aes(label = stratum_label(after_stat(stratum), after_stat(count)), colour = after_stat(stratum)),
            size = 1.7, lineheight = 0.85) +
  scale_colour_manual(values = stratum_text, na.value = "black", guide = "none") +
  scale_x_discrete(limits = c("Local", "Global"), labels = c("Local\n(at the system's locus)", "Global\n(large regulon or iModulon)"),
                   expand = c(0.2, 0.2)) +
  scale_fill_manual(values = color_palette_layers, guide = "none") +
  labs(subtitle = paste0(sum(sankey_counts$n), " defense systems, ", n_distinct(regulation$reference), " species")) +
  theme_void() +
  theme(text = element_text(size = 6), axis.text.x = element_text(size = 6), plot.subtitle = element_text(size = 6),
        plot.margin = margin(4, 4, 4, 4))
})
suppl_known

suppl_known_species = regulation %>%
  count(reference, category) %>%
  mutate(species = factor(sp_names[reference], levels = rev(sort(sp_names))),
         category = factor(category, levels = rev(names(color_palette_chr)))) %>%
  ggplot() +
  geom_col(aes(x = n, y = species, fill = category)) +
  scale_fill_manual(values = color_palette_chr, breaks = names(color_palette_chr), name = NULL) +
  xlab("Number of defense systems") +
  theme_figure() +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom", legend.key.size = unit(2, "mm")) +
  guides(fill = guide_legend(ncol = 2))
suppl_known_species
ggsave(paste0(qc_dir, "imodulons-regulation-per-species.pdf"), suppl_known_species, height = 60, width = 80, unit = "mm")

# Supplementary figure, global vs local (iModulons): island co-regulation (as Figure 4a), one island's systems, candidate
# local regulators (as Figure 4c), and the share of defense systems with a local or a global regulation
suppl_islands + (suppl_example + ggtitle("One island")) +
  (suppl_regulators + ggtitle("Candidate local regulators")) + (suppl_known + ggtitle("Local and global regulation")) +
  plot_layout(ncol = 2, heights = c(0.7, 1.3)) + plot_annotation(tag_levels = "a") & theme(plot.title = element_text(size = 6))
ggsave(paste0(qc_dir, "imodulons-global-local.pdf"), height = 170, width = 180, unit = "mm")

# Save the panels for 00-utilities/figure-panels.R (I of Figure 4 and Suppl. Figure 12) -----

saveRDS(list(suppl_known = suppl_known, island_shown = suppl_islands), paste0(panels_dir, "panels-global-local.rds"))
