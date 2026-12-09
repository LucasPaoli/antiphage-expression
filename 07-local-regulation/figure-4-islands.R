# The goal of this script is to draw the Picard-T panels of Figure 4 on island-level regulation and local regulators
# (0-prep-islands.R):
#   a. island co-regulation, at the system level (median CLR of a system's genes), |r| (Spearman, panel_method; a regulator acting in opposite
#      directions on two systems still links them, as the preprint), AT-adjusted correlations (panel_a_adjustment): per island
#      with 2+ systems, the median |r| between its systems (within island), and the same minus the median |r| of its
#      systems with the systems elsewhere in the genome; each also as the median per locus (islands at the same
#      chromosomal position in several strains, e.g. the immigration control region in 8 strains, count once; or per
#      strain: panel_a_grouping); Wilcoxon signed-rank of the difference against 0. The
#      supplementary panel adds the genes of the island: one point per island (median |r| of its systems in each context), the other systems of the island, embedded non-defense genes
#      (on a TU of the system / other TUs), flanking genes (each gene set as its median CLR), and systems elsewhere; paired Wilcoxon (islands) of each context against systems elsewhere. One
#      adjustment in the figure (panel_a_adjustment, AT adjusted: beyond the AT-rich / H-NS layer of Figure 3), raw and AT in
#      the supplementary panel
#   b. example island (NILS44): Spearman rho (panel_b_method; panel_b_adjustment, as panel a) across conditions between its genes, genes on the diagonal shaded by TU
#      (as Figure 2i), the regulator tested with the reporters marked *; its values are written next to the panels (to
#      redraw the heatmap of the earlier island panel)
#   c. candidate local regulators: |r| with a system (median CLR of its genes), the flanking genes (median CLR) and
#      random gene sets of the system's size (median |r| over n_random_sets of 0-prep-islands.R, drawn per system):
#      upper, laid out as panel a: the curated candidate regulators of the islands (no filter on their correlation),
#      |r| with each system of their island, and the same minus the |r| with that system's own size-matched random
#      sets (a regulator meets as many random sets as its island has systems, so that neither the best nor the median
#      system is chosen); per regulator x system pair and per regulator (median); Wilcoxon signed-rank against 0;
#      in the figure: a scatter per control (flanking genes, random sets; panel_c_controls), one point per regulator x
#      system pair (a regulator can follow one of its systems and not another), |r| with its system against the control
#      (the upper part above, island regulators against matched random sets, is saved as c_upper for a supplement), every candidate, in islands and next to lone systems (regulator-like CDS, not assumed to regulate), system
#      against flanking genes and random sets, lines joining a regulator's values: expected positive when it follows its
#      system more than both, expected negative otherwise; this is what informed the choice of the TFs to test
#      (labelled, the tested regulator x system pairs: AgrB (indirect), CopG, HTH1670, AlpA as candidates, LysR as a negative control next to AbiE, whose own regulator
#      AbiEi is the positive control); no test (the paired tests are in the options table)
# Correlations: 0-prep-islands.R computes every option (Pearson / Spearman, conditions / runs, adjustments); the panels
# show panel_method and display_samples (00-utilities); main-04bcd-correlation-options.tsv has the tests of panels a and
# c for every option.
# The panels are saved for Figure 4 (00-utilities/figure-panels.R draws them: B, C and D).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

islands_file = paste0(tables_dir, "main-04bcd-islands.xlsx")   # 0-prep-islands.R

panel_method = figure4_method  # panels a and c (00-utilities: Spearman, robust to a single extreme condition)
panel_b_method = panel_method  # panel b
panel_symbol = c("pearson" = "r", "spearman" = "rho")[[panel_method]]   # axis labels
panel_c_adjustment = figure4_adjustment   # panel c: one of 0-prep-islands.R regulator_adjustments (00-utilities: AT adjusted)
panel_a_grouping = "strain"    # panel a, second row: "locus" (islands at one chromosomal position in several strains) or "strain"
panel_a_adjustment = figure4_adjustment   # 00-utilities; one of the adjustments of 0-prep-islands.R (island_adjustments); AT adjusted: what
                                      # islands add beyond the AT-rich layer that Figure 3 identifies (the growth phase
                                      # adjustment has no such motivation), as the rest of Figure 4; both (raw, AT) in the
                                      # supplementary panel
panel_b_adjustment = panel_a_adjustment   # panel b: one of adjustment_levels (raw, AT adjusted)
panel_c_controls = "margins"   # panel c: "separate" (a scatter per control: flanking genes, random sets), "best" (the best of
                               # them) or "margins" (one scatter: |r| with the system minus each control, quadrants)

context_levels = c("Other system, same island", "Embedded genes, same TU", "Embedded genes, other TU", "Flanking genes", "Systems elsewhere")
context_colors = c("Other system, same island" = "#0F3C5F", "Embedded genes, same TU" = "#3F8C9E", "Embedded genes, other TU" = "#9CC5CF",
                   "Flanking genes" = "grey55", "Systems elsewhere" = "grey75")
regulator_classes = c("Expected positive", "Expected negative")   # panel c, lone systems: system above / not above the
                                      # flanking genes and the random sets
regulator_colors = c("Expected positive" = "#0F3C5F", "Expected negative" = "#CA8258")

regulator_adjustments_of = function(x) unique(x$adjustment)

# Load input data -----

island_options = read_result_table(islands_file, "island_pairs") %>% mutate(across(c(n_pairs, median_abs_r, median_r), as_number),
                                                                                    adjustment = factor(adjustment, levels = adjustment_levels))
regulator_options = read_result_table(islands_file, "regulators") %>%
  mutate(across(c(abs_r_system, sign_system, abs_r_flanking, abs_r_random, reporter_effect, reporter_q), as_number), across(c(tested, tested_target, positive_control), as.logical))
island_genes = read_result_table(islands_file, "island_genes") %>% mutate(across(c(Start, End), as_number))
locus_expression = picardt_expression(display_samples)   # 00-utilities: panel b

# The option of the figure (every adjustment of panel a for the supplementary panel)
island_pairs = island_options %>% filter(samples == display_samples, method == panel_method)
regulators = regulator_options %>% filter(samples == display_samples, method == panel_method, adjustment == panel_c_adjustment)

assertthat::assert_that(all(island_pairs$context %in% context_levels), panel_a_adjustment %in% island_pairs$adjustment)

# Process the input data -----

# a. Each context against systems elsewhere, paired by island (islands with both), for each adjustment
elsewhere = island_pairs %>% filter(context == "Systems elsewhere") %>% select(adjustment, island, elsewhere = median_abs_r)
a_tests = island_pairs %>%
  filter(context != "Systems elsewhere") %>%
  inner_join(elsewhere, by = c("adjustment", "island")) %>%
  group_by(adjustment, context) %>%
  summarize(n_islands = n(), median_difference = median(median_abs_r - elsewhere),
            p = if (n() >= 3) wilcox.test(median_abs_r, elsewhere, paired = TRUE, exact = FALSE)$p.value else NA_real_, .groups = "drop") %>%
  group_by(adjustment) %>%
  mutate(padj = p.adjust(p, method = "BH"), stars = ifelse(is.na(padj), "", significance_stars(padj))) %>%
  ungroup()
a_tests %>% print(n = 20)
island_pairs %>% group_by(adjustment, context) %>% summarize(n_islands = n(), median_abs_r = round(median(median_abs_r), 2), median_r = round(median(median_r), 2), .groups = "drop") %>%
  print(n = 20)

# c. Upper: island regulator x system pairs, each system against its own size-matched random sets (paired Wilcoxon over
# the pairs; per regulator, the median paired difference, in the options table); lower: one point per regulator x
# system pair (a regulator can follow one of its systems and not another), against the flanking genes and the random
# sets (paired, options table only)
regulator_tests = function(x){
  per_regulator = x %>%
    group_by(context, reference, regulator, product, kind, tested, tested_TF) %>%
    summarize(n_systems = n(), defense_system = paste(defense_system, collapse = ";"),
              across(c(abs_r_system, abs_r_flanking, abs_r_random), ~ median(.x, na.rm = TRUE)), .groups = "drop") %>%
    mutate(abs_r_flanking = ifelse(is.nan(abs_r_flanking), NA_real_, abs_r_flanking)) %>%
    mutate(class = ifelse(abs_r_system > pmax(abs_r_flanking, abs_r_random, na.rm = TRUE), regulator_classes[1], regulator_classes[2]))
  island_pairs = x %>% filter(context == "Island")
  island_diff = island_pairs %>% group_by(regulator) %>% summarize(d = median(abs_r_system - abs_r_random), .groups = "drop")
  upper = bind_rows(
    tibble(row = "upper", group = "Island regulator x system pairs", against = "Random genes", test = "paired Wilcoxon", n = nrow(island_pairs),
           median_system = median(island_pairs$abs_r_system), median_other = median(island_pairs$abs_r_random),
           p = if (nrow(island_pairs) >= 3) wilcox.test(island_pairs$abs_r_system, island_pairs$abs_r_random, paired = TRUE, exact = FALSE)$p.value else NA_real_),
    tibble(row = "upper (per regulator)", group = "Island regulators, median paired difference", against = "Random genes",
           test = "Wilcoxon signed-rank", n = nrow(island_diff), median_system = median(island_diff$d), median_other = 0,
           p = if (nrow(island_diff) >= 3) wilcox.test(island_diff$d, exact = FALSE)$p.value else NA_real_))
  pairs = x %>% mutate(class = ifelse(abs_r_system > pmax(abs_r_flanking, abs_r_random, na.rm = TRUE), regulator_classes[1], regulator_classes[2]))
  lower = pairs %>%
    pivot_longer(c(abs_r_flanking, abs_r_random), names_to = "against", values_to = "abs_r_other") %>%
    mutate(against = c("abs_r_flanking" = "Flanking genes", "abs_r_random" = "Random genes")[against]) %>%
    group_by(against) %>%
    summarize(row = "lower", group = "All regulator x system pairs", test = "paired Wilcoxon", n = sum(!is.na(abs_r_other)),
              median_system = median(abs_r_system), median_other = median(abs_r_other, na.rm = TRUE),
              p = if (n >= 3) wilcox.test(abs_r_system, abs_r_other, paired = TRUE, exact = FALSE)$p.value else NA_real_, .groups = "drop")
  tests = bind_rows(upper, lower) %>%   # upper: one test per unit, as panel a; lower: BH over its two tests
    group_by(family = row == "lower") %>% mutate(padj = if (first(family)) p.adjust(p, method = "BH") else p) %>% ungroup() %>% select(-family) %>%
    mutate(stars = ifelse(is.na(padj), "", significance_stars(padj)), label = ifelse(is.na(padj), "", sprintf("p = %.2g %s", padj, stars)))
  list(per_regulator = per_regulator, island_pairs = island_pairs, pairs = pairs, tests = tests)
}
c_result = regulator_tests(regulators)
per_regulator = c_result$per_regulator
c_rows = c("Its defense system", "Flanking genes", "Random genes")
# Upper, as panel a: |r| with each system of the island and minus its matched random sets, per pair and per regulator
c_units = c("upper" = "Per pair", "upper (per regulator)" = "Per regulator")
c_measures = c("system" = "With island\nsystems", "difference" = "Minus matched\nrandom genes")
c_upper_values = bind_rows(
  c_result$island_pairs %>% transmute(unit = c_units[[1]], regulator, system = abs_r_system, difference = abs_r_system - abs_r_random),
  c_result$island_pairs %>% group_by(regulator) %>%
    summarize(unit = c_units[[2]], system = median(abs_r_system), difference = median(abs_r_system - abs_r_random), .groups = "drop"))
c_upper_n = c_upper_values %>% count(unit) %>% deframe()
c_upper = c_upper_values %>%
  pivot_longer(c(system, difference), names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(c_measures[measure], levels = c_measures), unit = factor(unit, levels = rev(c_units)))
c_upper_tests = c_result$tests %>% filter(row %in% names(c_units)) %>%
  mutate(unit = factor(c_units[row], levels = rev(c_units)), measure = factor(c_measures[["difference"]], levels = c_measures))
# Lower: one point per regulator x system pair, |r| with its system against the best of its controls (flanking genes,
# random sets): below the diagonal, expected positive; tested pairs labelled with the TF and the system, coloured by the
# signed r with the system (fill); the tested pairs larger, outlined and labelled
c_pairs = c_result$pairs
c_lower = c_pairs %>%
  mutate(best = pmax(abs_r_flanking, abs_r_random, na.rm = TRUE),
         label = paste0(tested_TF, " / ", str_remove(str_remove(defense_system, "^.*contig_[0-9]+_"), "_[0-9]+$"),
                        ifelse(positive_control %in% TRUE, " (positive control)", "")),
         marker = paste(context, kind, sep = ", "),   # columns only: the saved panel draws in a fresh session
         r_system = abs_r_system * sign_system)
c_lower %>% filter(tested_target) %>% select(label, kind, abs_r_system, abs_r_flanking, abs_r_random, class, reporter_effect, reporter_q) %>% arrange(class) %>% print(n = 30)
c_controls = c("abs_r_flanking" = "Flanking genes", "abs_r_random" = "Random gene sets", "best" = "Best control")
c_scatter = c_lower %>%   # one row per pair and control shown (panel_c_controls)
  pivot_longer(all_of(if (panel_c_controls == "best") "best" else c("abs_r_flanking", "abs_r_random")), names_to = "control_kind", values_to = "control") %>%
  filter(!is.na(control)) %>%
  mutate(control_kind = factor(c_controls[control_kind], levels = c_controls))
c_tests = c_result$tests
c_tests
c_pairs %>% count(context, kind, class, tested_target) %>% print()
c_pairs %>% filter(tested_target) %>% select(context, tested_TF, defense_system, class, abs_r_system, abs_r_flanking, abs_r_random) %>% print(n = 30)

# Generate the plots -----

plot_island_contexts = function(x, tests){
  # one row per context, one point per island; stars: each context against systems elsewhere (paired by island)
  x %>%
  mutate(context = factor(context, levels = rev(context_levels))) %>%
  ggplot(aes(x = median_abs_r, y = context, colour = context)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3, fill = NA) +
  geom_point(size = 0.6, alpha = 0.7, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_text(aes(x = 1.04, y = context, label = stars), size = 1.8, hjust = 0, inherit.aes = FALSE,
            data = tests %>% mutate(context = factor(context, levels = rev(context_levels)))) +
  scale_colour_manual(values = context_colors, guide = "none") +
  scale_x_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +
  coord_cartesian(clip = "off") +
  labs(x = paste0("|", panel_symbol, "| with the island's defense systems\n(median per island)")) +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), plot.subtitle = element_text(size = 5.5),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
}
# Panel a, per island with 2+ systems (panel_a_adjustment): the median |r| between its systems (within island), and the
# same minus the median |r| of its systems with the systems elsewhere in its genome (one point per island); and the
# median of each over the islands of a locus (panel_a_grouping: islands at the same chromosomal position in several
# strains, 0-prep-islands.R, are one observation) or of a strain. Wilcoxon signed-rank of the difference against 0.
island_vs_elsewhere = function(adj, pairs = island_pairs){
  per_island = pairs %>%
    filter(adjustment == adj, context %in% c("Other system, same island", "Systems elsewhere")) %>%
    select(reference, locus, island, context, median_abs_r) %>%
    pivot_wider(names_from = context, values_from = median_abs_r) %>%
    filter(!is.na(`Other system, same island`), !is.na(`Systems elsewhere`)) %>%
    transmute(reference, locus, island, within = `Other system, same island`, difference = within - `Systems elsewhere`)
  grouped = function(x, by, unit) x %>% group_by(group = .data[[by]]) %>%
    summarize(unit = unit, n_islands = n(), within = median(within), difference = median(difference), .groups = "drop")
  bind_rows(per_island %>% mutate(unit = "Per island", group = island, n_islands = 1L),
            grouped(per_island, "locus", "Per locus"), grouped(per_island, "reference", "Per strain")) %>%
    mutate(adjustment = adj)
}
a_values = map_dfr(levels(droplevels(island_pairs$adjustment)), island_vs_elsewhere)
assertthat::assert_that(any(a_values$adjustment == panel_a_adjustment), msg = "Well, no island with both same-island and elsewhere systems")
island_tests = function(values) values %>%
  group_by(adjustment, unit) %>%
  summarize(n = n(), median_within = median(within), median_difference = median(difference), share_above_0 = mean(difference > 0),
            p = if (n() >= 3) wilcox.test(difference, mu = 0, exact = FALSE)$p.value else NA_real_, .groups = "drop") %>%
  mutate(label = ifelse(is.na(p), "", sprintf("p = %.2g %s", p, significance_stars(p))))
a_main_tests = island_tests(a_values)
a_main_tests %>% print(n = 20)   # all adjustments and units; the figure shows panel_a_adjustment, per island and panel_a_grouping
a_values %>% filter(adjustment == panel_a_adjustment, unit == "Per locus") %>% select(locus = group, n_islands, within, difference) %>% arrange(desc(n_islands)) %>% print(n = 40)   # loci

a_units = c("Per island", c("locus" = "Per locus", "strain" = "Per strain")[[panel_a_grouping]])
a_measures = c("within" = "Within island", "difference" = "Within island\nminus elsewhere")
a_long = a_values %>%
  filter(adjustment == panel_a_adjustment, unit %in% a_units) %>%
  pivot_longer(c(within, difference), names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(a_measures[measure], levels = a_measures), unit = factor(unit, levels = rev(a_units)))
a_n = a_long %>% filter(measure == a_measures[["within"]]) %>% count(unit) %>% deframe()
panel_a = a_long %>%
  ggplot(aes(x = value, y = unit, colour = unit)) +
  geom_vline(aes(xintercept = x), linetype = "dashed", linewidth = 0.2, colour = "grey40",
             data = tibble(measure = factor(a_measures[["difference"]], levels = a_measures), x = 0)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3, fill = NA) +
  geom_point(size = 0.6, alpha = 0.7, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_text(aes(x = Inf, y = unit, label = label), size = 1.7, hjust = 1, vjust = 0, inherit.aes = FALSE,
            position = position_nudge(y = 0.3),   # above the box (half-height 0.25) and the jittered points
            data = a_main_tests %>% filter(adjustment == panel_a_adjustment, unit %in% a_units) %>%
              mutate(measure = factor(a_measures[["difference"]], levels = a_measures), unit = factor(unit, levels = rev(a_units)))) +
  facet_wrap(~ measure, nrow = 1) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +   # a narrow panel
  scale_colour_manual(values = set_names(c("#0F3C5F", "#CA8258"), a_units), guide = "none") +
  scale_y_discrete(labels = set_names(paste0(names(a_n), "\n(", a_n, ")"), names(a_n))) +
  labs(x = paste0("|", panel_symbol, "| between defense systems (median)"),
       subtitle = paste0("Islands with 2+ systems (", panel_a_adjustment, "); elsewhere: their systems\nwith the other systems of the genome; stars: vs 0")) +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), plot.subtitle = element_text(size = 5.5),
        strip.text = element_text(size = 6, face = "bold"), panel.spacing.x = unit(3, "mm"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
panel_a

# Supplementary: all contexts (embedded and flanking genes, Reviewer 1, 3c), raw and AT adjusted side by side
plot_island_contexts(island_pairs, a_tests) +
  facet_grid(~ adjustment) +
  labs(subtitle = paste0(n_distinct(island_pairs$island), " bona fide islands; stars: vs systems elsewhere (paired by island)")) +
  theme(strip.text = element_text(size = 6, face = "bold"), panel.spacing.x = unit(4, "mm"))
ggsave(paste0(qc_dir, "island-coexpression-adjustments.pdf"), height = 55, width = 120, unit = "mm")

# Tests of panels a and c for every correlation option (the figure shows one: shown)
options_grid = expand_grid(o_samples = sample_kinds, o_method = correlation_methods)
option_tests = pmap_dfr(options_grid, function(o_samples, o_method){
  pairs = island_options %>% filter(samples == o_samples, method == o_method)
  a = map_dfr(levels(droplevels(pairs$adjustment)), ~ island_vs_elsewhere(.x, pairs)) %>% island_tests() %>%
    transmute(panel = "a", adjustment = as.character(adjustment), group = unit, n, statistic = "within minus elsewhere, median",
              value = median_difference, p)
  c = map_dfr(regulator_adjustments_of(regulator_options), function(adj){
    regulator_tests(regulator_options %>% filter(samples == o_samples, method == o_method, adjustment == adj))$tests %>%
      transmute(panel = "c", adjustment = adj, group = paste(group, "vs", against, paste0("(", test, ")")), n, statistic = "system minus other, medians",
                value = median_system - median_other, p = padj)
  })
  bind_rows(a, c) %>% mutate(samples = o_samples, method = o_method, .before = 1)
}) %>%
  mutate(shown = samples == display_samples & method == panel_method &
           ((panel == "a" & adjustment == panel_a_adjustment & group %in% a_units) | (panel == "c" & adjustment == panel_c_adjustment)))
option_tests %>% filter(panel == "a", group == "Per island") %>% select(-panel, -statistic) %>% print(n = 30)
write_tsv(option_tests, paste0(tables_dir, "main-04bcd-correlation-options.tsv"))

example_strain = unique(island_genes$reference)
example_expression = adjusted_expression(locus_expression %>% filter(reference == example_strain), panel_b_adjustment,   # 00-utilities
                                         read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T", genome == example_strain),
                                         read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c")$Geneid)
panel_b = plot_locus_correlations(island_genes %>% select(Geneid, label, tu_id, Start),
                                  example_expression,
                                  title = paste0(example_strain, " island", ifelse(panel_b_adjustment == "raw", "", paste0(" (", panel_b_adjustment, ")"))), method = panel_b_method)   # 00-utilities
panel_b

# The gene track under the matrix, drawn as Figures 3A and 5B draw theirs (gene_track_layers,
# 00-utilities/figure-helpers.R), on the island's own genomic coordinates: an island has no canonical orientation a
# reader expects, so orient_locus() is called without mirror_if_minus, which Figure 5 alone asks for. The arrows
# follow each gene's strand, and this island carries genes on both.
# The published figure composed this panel from a script of its own, which this pipeline did not carry, so the track
# of Figure 4C was the only one of the paper not redrawn here.
island_locus = island_genes %>%
  transmute(Geneid, gene = label, start = Start, end = End, strand = Strand) %>%
  orient_locus()
panel_b_genes = ggplot() +
  gene_track_layers(island_locus) +
  scale_x_continuous(labels = locus_bp_labels(island_locus)) +   # the genome's coordinates, mirrored locus or not
  theme_minimal() +
  theme(legend.position = "none", axis.title = element_blank(), axis.text.y = element_blank(),
        panel.grid = element_blank(), text = element_text(size = 6))
panel_b_genes

# Values of the heatmap, in the gene order of the panel (to redraw the earlier island panel)
example_r = cor(clr_matrix(example_expression %>% filter(Geneid %in% island_genes$Geneid), drop_constant = FALSE)[, arrange(island_genes, Start)$Geneid], method = panel_b_method)
as_tibble(example_r, rownames = "Geneid") %>%
  left_join(island_genes %>% select(Geneid, label, tu_id, Start), by = "Geneid") %>%
  relocate(Geneid, label, tu_id, Start) %>%
  write_tsv(paste0(tables_dir, "main-04b-island-", panel_b_method,
                   ifelse(panel_b_adjustment == "raw", "", paste0("-", str_to_lower(str_replace_all(panel_b_adjustment, "[ +]+", "-")))), ".tsv"))

panel_c = c_upper %>%
  ggplot(aes(x = value, y = unit, colour = unit)) +
  geom_vline(aes(xintercept = x), linetype = "dashed", linewidth = 0.2, colour = "grey40",
             data = tibble(measure = factor(c_measures[["difference"]], levels = c_measures), x = 0)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3, fill = NA) +
  geom_point(size = 0.5, alpha = 0.6, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_text(aes(x = Inf, y = unit, label = label), size = 1.7, hjust = 1, vjust = 0, inherit.aes = FALSE,
            position = position_nudge(y = 0.3), data = c_upper_tests) +   # above the box, as panel a
  facet_wrap(~ measure, nrow = 1, scales = "free_x") +
  scale_x_continuous(breaks = scales::breaks_extended(3)) +   # a narrow panel
  scale_colour_manual(values = set_names(c("#0F3C5F", "#CA8258"), c_units), guide = "none") +
  scale_y_discrete(labels = set_names(paste0(names(c_upper_n), "\n(", c_upper_n, ")"), names(c_upper_n))) +
  labs(x = paste0("|", panel_symbol, "| of island regulators (", panel_c_adjustment, ")"),
       subtitle = "Island regulators (no filter); random:\nsize-matched gene sets; stars: vs 0") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), plot.subtitle = element_text(size = 5.5),
        strip.text = element_text(size = 6, face = "bold"), panel.spacing.x = unit(3, "mm"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
panel_c

c_shapes = scale_shape_manual(values = c("Island, TF" = 21, "Lone system, TF" = 24, "Island, indirect" = 22, "Lone system, indirect" = 23),
                              labels = c("Island, TF" = "Island", "Lone system, TF" = "Lone system", "Island, indirect" = "Island, indirect*",
                                         "Lone system, indirect" = "Lone system, indirect*"), name = "* no DNA-binding domain")
c_fill = if (requireNamespace("scico", quietly = TRUE)) scico::scale_fill_scico(palette = "vik", limits = c(-1, 1), name = paste(panel_symbol, "with\nits system")) else
  scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c05621", limits = c(-1, 1), name = paste(panel_symbol, "with\nits system"))   # as panel b
c_theme = theme_minimal() +
  theme(text = element_text(size = 6), plot.subtitle = element_text(size = 5.5), legend.position = "bottom", legend.box = "vertical",
        legend.key.size = unit(2, "mm"), legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0, "mm"), panel.grid.minor = element_blank(),
        strip.text = element_text(size = 6, face = "bold"), panel.spacing.x = unit(3, "mm"))
panel_c_lower = c_scatter %>%
  ggplot(aes(x = abs_r_system, y = control)) +
  annotate("polygon", x = c(0, 1, 1), y = c(0, 0, 1), fill = "grey95") +   # below the diagonal: expected positive
  geom_abline(slope = 1, intercept = 0, linewidth = 0.2, colour = "grey50", linetype = "dashed") +
  annotate("text", x = 0.98, y = 0.03, label = "expected\npositive", hjust = 1, vjust = 0, size = 1.7, colour = "grey40") +
  annotate("text", x = 0.02, y = 0.97, label = "expected\nnegative", hjust = 0, vjust = 1, size = 1.7, colour = "grey40") +
  geom_point(aes(shape = marker, fill = r_system), size = 1, stroke = 0.15, colour = "grey40", data = . %>% filter(!tested_target)) +
  geom_point(aes(shape = marker, fill = r_system), size = 2, stroke = 0.6, colour = "black", data = . %>% filter(tested_target)) +
  ggrepel::geom_text_repel(aes(label = label), size = 1.5, segment.size = 0.15, segment.colour = "grey40", max.overlaps = Inf,
                           force = 3, min.segment.length = 0, box.padding = 0.2, seed = 1, data = . %>% filter(tested_target)) +
  facet_wrap(~ control_kind, nrow = 1) +
  c_shapes + c_fill +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(0)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(0)) +
  coord_equal(clip = "off") +
  labs(x = paste0("|", panel_symbol, "| with its system (", panel_c_adjustment, ")"), y = paste0("|", panel_symbol, "| with the control"),
       subtitle = paste0("Candidate regulators: one point per regulator x system pair (", nrow(c_lower), ")")) +
  guides(shape = guide_legend(ncol = 2, order = 2, override.aes = list(fill = "grey80")), fill = guide_colourbar(order = 1, direction = "horizontal", title.position = "top", barwidth = unit(18, "mm"), barheight = unit(1.5, "mm"))) +
  c_theme
if (panel_c_controls == "margins"){   # one scatter: the margin over each control (00-utilities plot_regulator_margins)
  c_margins = c_lower %>%
    mutate(margin_flanking = abs_r_system - abs_r_flanking, margin_random = abs_r_system - abs_r_random, highlight = tested_target) %>%
    filter(!is.na(margin_flanking))
  panel_c_lower = plot_regulator_margins(c_margins, panel_symbol, panel_c_adjustment,
                                         paste0("Candidate regulators: one point per regulator x system pair (", nrow(c_margins), ")"))
}
panel_c_lower

(panel_a | panel_b | panel_c_lower) + plot_layout(widths = c(2, 1, 1.4))   # the upper part (panel_c): supplementary
ggsave(paste0(qc_dir, "islands.pdf"), height = 100, width = 180, unit = "mm")

saveRDS(list(a = panel_a, b = panel_b, b_genes = panel_b_genes, c = panel_c_lower, c_upper = panel_c),
        paste0(panels_dir, "panels-islands.rds"))   # B, C and D of Figure 4
fresh_check = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(sprintf(
  "suppressMessages(library(tidyverse)); for (p in readRDS('%s')) invisible(ggplotGrob(p)); cat('panels ok')", paste0(panels_dir, "panels-islands.rds")))),
  stdout = TRUE, stderr = TRUE))   # the saved panels draw in a fresh session, as 00-utilities/figure-panels.R does
assertthat::assert_that(any(grepl("panels ok", fresh_check)), msg = paste(c("Well, a saved panel does not draw in a fresh session:", fresh_check), collapse = "\n"))
