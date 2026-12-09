# The goal of this script is to show the co-expression of the CBASS II genes of NILS08, gene by gene (Reviewer 1: the
# CBASS genes are not co-expressed as one unit), as a pairs plot: r above the diagonal (cbass_method: Pearson, as
# Figure 2), one point per condition below it, and each gene's CLR distribution on it. As all Picard-T co-expression of
# the revision, values are per condition (replicate runs averaged, 01-picardt-correlations.R), not per run (replicates
# are not independent): the 6 media x 2 phases (a run reassigned by the curation is a replicate of its medium and
# phase, 00-utilities picardt_condition).
# The transcript-level view of the same TU (coverage, ribosome binding sites) is 02-figure-cbass-tu-uncoupling.R.
# Two versions side by side: (a) all conditions; (b) the same conditions, with the M9 glucose overnight mean taken
# without its outlying run (excluded_run; the runs of that condition are printed), to show what that one run does.
# The M9 overnight point is drawn in orange in the scatters. With 12 points, one far point can set Pearson r: the
# influence sheet gives r with each condition left out.
#
# This is panel B of Suppl. Figure 3 (00-utilities/figure-panels.R draws it from panels-cbass-pairs.rds).
#
# Output: 02-transcriptional-units/cbass-locus/panels-cbass-pairs.rds and suppl-03b-cbass-pairs.xlsx (the data behind
#   it, version a and b): points (one row per condition and gene, CLR), scatter (one row per pair of genes and
#   condition), correlations (r, p, n per pair), influence (r of each pair with each condition left out), densities (the
#   diagonal curves), outlier_runs (the runs of the M9 overnight condition and its mean with and without excluded_run)

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions


# The CBASS II system of NILS08, in transcription order. HNH is not part of the DefenseFinder call (3362-3365) but is
# co-transcribed with SAVED (02-transcriptional-units/01-run-opdetect.py), and is the likely nuclease module of a
# Cap4-like effector, so it is kept here.
strain = "NILS08"
cbass_dict = c(
  "NILS08-contig_1_3361" = "HNH",
  "NILS08-contig_1_3362" = "SAVED",
  "NILS08-contig_1_3363" = "Cyclase",
  "NILS08-contig_1_3364" = "ThiF",
  "NILS08-contig_1_3365" = "JAB"
)

cbass_method = figure2_method   # 00-utilities: Pearson, as the gene pairs of Figure 2
outlier_condition = c(medium = "M7", phase = "ON")   # M9 +2% glucose overnight (medium_dict, 00-utilities)
# The run of outlier_condition left out of its mean in version b: the M9 overnight run with the outlying CBASS profile
# (JAB far below the other conditions); the condition's other QC-passed run, R1, is kept (R2 failed the curation)
excluded_run = cbass_excluded_run   # 00-utilities: Figure 2H is drawn without this run, so the two name one run

# Load input data -----

cbass_clr = picardt_expression(display_samples) %>%   # 00-utilities: conditions (or runs, as the preprint)
  filter(reference == strain, Geneid %in% names(cbass_dict)) %>%
  mutate(gene = factor(cbass_dict[Geneid], levels = cbass_dict)) %>%
  select(condition = sample, phase, gene, clr)   # "condition": one point per sample

cbass_runs = picardt_expression("runs") %>%   # 00-utilities: QC-passed runs, for version b
  filter(reference == strain, Geneid %in% names(cbass_dict)) %>%
  mutate(gene = factor(cbass_dict[Geneid], levels = cbass_dict)) %>%
  select(run = sample, condition, phase, gene, clr)

# Sanity checks
assertthat::assert_that(n_distinct(cbass_clr$gene) == length(cbass_dict), msg = "Well, some CBASS genes are not in the condition table")

cbass_clr %>% group_by(gene) %>% summarize(n_conditions = n_distinct(condition))
cbass_clr %>% distinct(condition, phase) %>% count(phase)

# Pairwise co-expression -----
# Every ordered pair of genes, so that the grid can carry the scatter below the diagonal, the correlation above it and
# the distribution on it. Axes: the CLR range of each version (without the excluded condition, the range shrinks).

cbass_genes = levels(cbass_clr$gene)

cbass_tables = function(clr){
  clr_range = range(clr$clr)
  pairs = clr %>%
    rename(gene_x = gene, clr_x = clr) %>%
    left_join(clr %>% rename(gene_y = gene, clr_y = clr),
              # intentionally many-to-many: every gene against every gene, per condition
              by = c("condition", "phase"), relationship = "many-to-many") %>%
    mutate(position = case_when(as.integer(gene_x) <  as.integer(gene_y) ~ "scatter",
                                as.integer(gene_x) >  as.integer(gene_y) ~ "correlation",
                                TRUE                                     ~ "distribution"),
           is_outlier = str_detect(condition, paste0("-", outlier_condition[["medium"]], "-")) & phase == outlier_condition[["phase"]])
  correlations = pairs %>%
    filter(position == "correlation") %>%
    group_by(gene_x, gene_y) %>%
    summarize(r = cor(clr_x, clr_y, method = cbass_method),
              p_value = suppressWarnings(cor.test(clr_x, clr_y, method = cbass_method, exact = FALSE))$p.value,
              n_conditions = n(), .groups = "drop") %>%
    mutate(label = paste0(sprintf("%+.2f", r), "\n",
                          ifelse(p_value < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p_value)))))
  # the diagonal shows each gene's CLR distribution, as a density normalised to the panel height
  distributions = clr %>%
    group_by(gene) %>%
    group_modify(~ as_tibble(density(.x$clr, n = 512, from = clr_range[1], to = clr_range[2])[c("x", "y")])) %>%
    ungroup()
  spread = clr %>%
    group_by(gene) %>%
    summarize(label = paste0(unique(gene), "\nsd ", sprintf("%.2f", sd(clr))), .groups = "drop")
  list(pairs = pairs, correlations = correlations, distributions = distributions, spread = spread, n_conditions = n_distinct(clr$condition),
       range = clr_range)
}

all_conditions = cbass_tables(cbass_clr)

# Version b: the outlier condition's mean without its outlying run
outlier_runs = cbass_runs %>%
  filter(str_detect(condition, paste0("-", outlier_condition[["medium"]], "-")), phase == outlier_condition[["phase"]])
assertthat::assert_that(n_distinct(outlier_runs$run) > 1, msg = "Well, the outlier condition has fewer than two runs")
outlier_runs %>% select(run, gene, clr) %>% pivot_wider(names_from = gene, values_from = clr) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2))) %>% print()
assertthat::assert_that(excluded_run %in% outlier_runs$run, msg = "Well, excluded_run is not a run of the outlier condition")
message("version b: ", excluded_run, " left out of the mean of ", unique(outlier_runs$condition))
outlier_mean = outlier_runs %>% group_by(condition, gene) %>% summarize(all_runs = mean(clr), without_run = mean(clr[run != excluded_run]), .groups = "drop")
check = outlier_mean %>% inner_join(cbass_clr, by = c("condition", "gene"))
if (max(abs(check$all_runs - check$clr)) > 1e-6) warning("The mean of the runs differs from the condition table for ", unique(check$condition))
cbass_clr_b = cbass_clr %>%   # the condition table, with the outlier condition's mean without the run
  left_join(outlier_mean %>% select(condition, gene, without_run), by = c("condition", "gene")) %>%
  mutate(clr = coalesce(without_run, clr)) %>% select(-without_run)
outlier_mean %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>% print()
without_run = cbass_tables(cbass_clr_b)

versions = list("a. all runs" = list(clr = cbass_clr, tables = all_conditions), "b. without the run" = list(clr = cbass_clr_b, tables = without_run))
correlations = map_dfr(versions, ~ .x$tables$correlations %>% select(gene_x, gene_y, r, p_value, n_conditions), .id = "version")
correlations %>% pivot_wider(names_from = version, values_from = c(r, p_value, n_conditions)) %>% print(n = Inf, width = 200)

# Influence: r of each pair with each condition left out (one far point can set Pearson r with 12 points)
influence = map_dfr(versions, function(v){
  wide = v$clr %>% select(condition, gene, clr) %>% pivot_wider(names_from = gene, values_from = clr)
  pairs = combn(cbass_genes, 2, simplify = FALSE)
  map_dfr(wide$condition, function(left_out){
    w = wide %>% filter(condition != left_out)
    map_dfr(pairs, ~ tibble(gene_x = .x[2], gene_y = .x[1], left_out = left_out, r = cor(w[[.x[2]]], w[[.x[1]]], method = cbass_method)))
  })
}, .id = "version") %>%
  left_join(correlations %>% transmute(version, gene_x = as.character(gene_x), gene_y = as.character(gene_y), r_all = r), by = c("version", "gene_x", "gene_y")) %>%
  mutate(change = r - r_all)
influence %>% group_by(version, gene_x, gene_y) %>% slice_max(abs(change), n = 1) %>% ungroup() %>%
  mutate(across(c(r, r_all, change), ~ round(.x, 2))) %>% print(n = Inf, width = 200)   # the most influential condition per pair

# Plot -----

theme_cbass_panel = theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_line(colour = "grey40", linewidth = .2),
        axis.ticks.length = unit(1.5, "pt"),
        axis.title = element_blank(),
        # tick marks stay on every panel that has a meaningful scale, but the
        # numbers are added back only along the bottom row and the left column
        axis.text = element_blank(),
        plot.margin = margin(1, 1, 1, 1))

make_cbass_panel = function(tables, gene_col, gene_row){
  cbass_clr_range = tables$range
  on_bottom_row = gene_row == last(cbass_genes)
  on_left_column = gene_col == first(cbass_genes)
  is_diagonal = gene_col == gene_row
  is_lower = match(gene_col, cbass_genes) < match(gene_row, cbass_genes)

  if (is_diagonal){
    # diagonal: the gene's own CLR distribution. The density is rescaled into
    # the panel, so the y axis carries no meaning and is dropped entirely.
    panel = ggplot(tables$distributions %>% filter(gene == gene_col)) +
      geom_ribbon(aes(x = x, ymin = 0, ymax = y / max(y)), fill = "grey75") +
      geom_text(aes(x = cbass_clr_range[2], y = 1, label = label), size = 1.9,
                lineheight = 1.4, fontface = "bold", hjust = 1, vjust = 1,
                data = tables$spread %>% filter(gene == gene_col)) +
      scale_x_continuous(limits = cbass_clr_range) +
      scale_y_continuous(limits = c(0, 1.08), expand = c(0, 0)) +
      theme_cbass_panel +
      theme(axis.ticks.y = element_blank())

  } else if (is_lower){
    # below the diagonal: one point per condition
    panel = ggplot(tables$pairs %>% filter(gene_x == gene_col, gene_y == gene_row)) +
      geom_abline(linetype = "dashed", linewidth = .2, colour = "grey70") +
      geom_point(aes(x = clr_x, y = clr_y, colour = is_outlier), size = .5, alpha = .75) +
      scale_colour_manual(values = c("FALSE" = "grey25", "TRUE" = "#E07B39"), guide = "none") +
      geom_smooth(aes(x = clr_x, y = clr_y), method = "lm", formula = y ~ x,
                  se = FALSE, colour = "black", linewidth = .3) +
      coord_cartesian(xlim = cbass_clr_range, ylim = cbass_clr_range) +   # zoom, not scale limits: the fitted line is
      theme_cbass_panel                                                   # clipped at the panel edge, not dropped

  } else {
    # above the diagonal: r (cbass_method), on a diverging scale (negative: blue, positive: brown)
    panel = ggplot(tables$correlations %>% filter(gene_x == gene_col, gene_y == gene_row)) +
      geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = r)) +
      geom_text(aes(x = 0, y = 0, label = label), size = 2, lineheight = 1.4) +
      scico::scale_fill_scico(palette = 'vik', guide = "none", begin = .1, end = .9, limits = c(-1, 1)) +
      scale_x_continuous(limits = c(-1, 1)) +
      scale_y_continuous(limits = c(-1, 1)) +
      theme_cbass_panel +
      theme(axis.ticks = element_blank())
  }

  if (on_bottom_row){
    panel = panel + theme(axis.text.x = element_text(size = 6))
  }
  if (on_left_column & !is_diagonal){
    panel = panel + theme(axis.text.y = element_text(size = 6))
  }
  panel
}

cbass_pairs_plot = function(tables, title){
  panels = list()
  for (gene_row in cbass_genes){
    for (gene_col in cbass_genes){
      panels[[paste(gene_row, gene_col)]] = make_cbass_panel(tables, gene_col, gene_row)
    }
  }
  wrap_elements(wrap_plots(panels, ncol = length(cbass_genes)) +
                  plot_annotation(title = title, theme = theme(text = element_text(size = 7))))
}

plot_cbass_clr_pairs = (cbass_pairs_plot(all_conditions, paste0("a. All runs (", all_conditions$n_conditions, " conditions)")) |
                          cbass_pairs_plot(without_run, paste0("b. M9 +2% glucose overnight without run ", excluded_run, " (", without_run$n_conditions, " conditions)"))) +
  plot_annotation(title = paste0("NILS08 CBASS II, conditions (replicate runs averaged); ", str_to_title(cbass_method), " r"),
                  caption = "CLR expression; the diagonal shows each gene's distribution; orange: M9 +2% glucose overnight",
                  theme = theme(text = element_text(size = 7)))

print(plot_cbass_clr_pairs)

# Save the panel for 00-utilities/figure-panels.R (B of Suppl. Figure 3) -----

saveRDS(list(pairs = plot_cbass_clr_pairs), paste0(panels_dir, "panels-cbass-pairs.rds"))

# Write the tables -----

tables = list(
  points = map_dfr(versions, ~ .x$clr %>% select(condition, phase, gene, clr), .id = "version") %>%
    mutate(medium = unname(medium_dict[str_split_i(condition, "-", 2)]), .after = condition) %>% arrange(version, gene, condition),
  scatter = map_dfr(versions, ~ .x$tables$pairs %>% filter(position == "scatter") %>% select(condition, phase, gene_x, gene_y, clr_x, clr_y), .id = "version"),
  correlations = correlations,
  influence = influence,
  densities = map_dfr(versions, ~ .x$tables$distributions %>% rename(clr = x, density = y), .id = "version"),
  outlier_runs = outlier_runs %>% select(run, condition, phase, gene, clr) %>%
    left_join(outlier_mean %>% select(condition, gene, mean_all_runs = all_runs, mean_without_run = without_run), by = c("condition", "gene")) %>%
    mutate(excluded = run == excluded_run))
write_result_tables(tables, paste0(tables_dir, "suppl-03b-cbass-pairs.xlsx"))   # 00-utilities
