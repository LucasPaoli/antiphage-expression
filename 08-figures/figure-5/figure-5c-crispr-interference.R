# The goal of this script is to reproduce Figure 5c (CRISPR interference: the effect of the targeting plasmid in each
# strain x temperature) and its replicate-level supplement, from the assays repeated for the revision (three batches,
# suppl_table_5_ss, tab "Results"). Reviewer 2 asked for more replicates of the 37 C control and for the
# BW25113 comparison in the main figure.
#
# One row per transformation, with the plate count (CFU_plate_count) and the efficiency derived from it in the Sheet:
#   V_total_uL        = Dilution_facteur x V_recovery_uL
#   CFU_transfo       = CFU_plate_count x (V_total_uL / V_etale_uL) / (V_recovery_uL / 1000)
#   CFU_per_ng_of_DNA = CFU_transfo / mDNA_ng
# Replicates flagged Excluded_replicate in the Sheet (control failures, commented there) are left out, of the model and
# of the supplement.
#
# Model: negative binomial GLM on the raw plate counts (the efficiencies above are a scaling of them, kept for the
# figure), counts ~ replicate_id + ctlid + condition:targeting. replicate_id absorbs the transformation efficiency of
# each replicate (the comparator is then the empty vector of the same replicate), ctlid lets each control plasmid have
# its own effect (parked on the empty vector for the targeting constructs, so that the condition:targeting terms carry
# the interference), and condition:targeting gives one targeting effect per strain x temperature. The same fit is
# reparameterised against each control (crispr_estimates_vs) to check that the effect does not depend on the comparator.
#
# Output: 08-figures/main-05c-crispr-interference.xlsx (model, coefficients, controls, estimates,
# estimates_by_control, contrasts) and panels-figure-5c.rds (c for Figure 5C, replicates for Suppl. Fig. 15)

remove(list = ls())

# Libraries -----

library(tidyverse)
library(MASS, include.only = "glm.nb")   # include.only: MASS::select would mask dplyr::select
library(broom)
library(emmeans)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

crispr_file = paste0(tables_dir, "main-05c-crispr-interference.xlsx")   # output: one sheet per table

construct_levels = c("Empty vector", "Spacer only", "PAM only", "non-functional PAM + spacer", "targeting")
control_levels = c("Empty vector", "Spacer only", "PAM only")   # comparators of the targeting effect
batch_colors = c("#48C19D", "#185461", "#FAA588")               # the three batches, in the order of the Sheet
condition_order = rev(c("BW25113:37C", "ECOR-46:37C", "BW25113:20C", "ECOR-46:20C"))   # bottom to top in Figure 5c

# Load input data -----

crispr_interference = read_curated(ss = suppl_table_5_ss, sheet = "Results") %>%
  mutate(across(c(CFU_plate_count, CFU_per_ng_of_DNA, scale_factor_CFU_per_ng, targeting), as_number),
         Excluded_replicate = as.logical(Excluded_replicate)) %>%
  filter(!Excluded_replicate) %>%   # control failures, commented in the Sheet
  mutate(condition = paste(Strain, Temperature, sep = "_"),
         construct = factor(construct, levels = construct_levels),
         ctlid = if_else(targeting == 1, "Empty vector", as.character(construct)))   # targeting parked on the empty
                                                                                     # vector: the condition:targeting
                                                                                     # terms carry the interference
message(sprintf("%d transformations, %d replicates, %d batches, %d conditions", nrow(crispr_interference),
                n_distinct(crispr_interference$replicate_id), n_distinct(crispr_interference$Batch),
                n_distinct(crispr_interference$condition)))
crispr_interference %>% count(Strain, Temperature, construct) %>% pivot_wider(names_from = construct, values_from = n) %>% print()

# Each replicate against its own empty vector, the comparator of the model. Every empty vector point is then exactly 1.
# A plate with no colony is drawn at the detection limit of its dilution (scale_factor_CFU_per_ng, a plotting
# substitution only: the model is fitted on the raw counts, zeros included)
crispr_interference_points = crispr_interference %>%
  group_by(replicate_id) %>%
  mutate(ctrl_ev = CFU_per_ng_of_DNA[construct == "Empty vector"][1]) %>%
  ungroup() %>%
  mutate(zero = CFU_plate_count == 0,
         ratio = if_else(zero, scale_factor_CFU_per_ng, CFU_per_ng_of_DNA) / ctrl_ev)

# Fit the model -----

fit = glm.nb(CFU_plate_count ~ replicate_id + ctlid + condition:targeting, data = crispr_interference)
crispr_model = tibble(theta = fit$theta, se_theta = fit$SE.theta, resid_dev = deviance(fit), df_resid = df.residual(fit))
crispr_model %>% print()

# Compute the statistics -----

# Every coefficient, with Wald confidence intervals on the fold scale
crispr_interference_coefs = tidy(fit) %>%
  mutate(fold = exp(estimate), lo = exp(estimate - 1.96 * std.error), hi = exp(estimate + 1.96 * std.error))

# Control plasmids against the empty vector, pooled over the conditions (Reviewer 3, point 23)
crispr_interference_controls = crispr_interference_coefs %>%
  filter(str_detect(term, "^ctlid")) %>%
  transmute(control = str_remove(term, "^ctlid"), fold, lo, hi, p = p.value)
crispr_interference_controls %>% print()

# The four targeting effects, one per strain x temperature
crispr_interference_trends = emtrends(fit, ~ condition, var = "targeting")
condition_levels = as.data.frame(crispr_interference_trends)$condition   # the order emmeans uses, for the contrasts below

label_conditions = function(x)
  x %>% separate(condition, into = c("Strain", "Temperature"), sep = "_", remove = FALSE) %>%
    mutate(label = factor(paste(Strain, Temperature, sep = ":"), levels = condition_order))

crispr_interference_estimates = summary(crispr_interference_trends, infer = TRUE) %>%
  as_tibble() %>%
  transmute(condition, fold = exp(targeting.trend), lo = exp(asymp.LCL), hi = exp(asymp.UCL), p = p.value) %>%
  label_conditions()
crispr_interference_estimates %>% print()

# The same four effects against each of the other non-targeting plasmids: refitting with another parking level
# reparameterises the same fit, so this only changes the comparator of the targeting effect
crispr_estimates_vs = function(comparator){
  refit = glm.nb(CFU_plate_count ~ replicate_id + ctlid + condition:targeting,
                 data = crispr_interference %>% mutate(ctlid = if_else(targeting == 1, comparator, as.character(construct))))
  emtrends(refit, ~ condition, var = "targeting") %>%
    summary(infer = TRUE) %>%
    as_tibble() %>%
    transmute(comparator, condition, fold = exp(targeting.trend), lo = exp(asymp.LCL), hi = exp(asymp.UCL), p = p.value)
}
crispr_interference_estimates_by_control = map_dfr(control_levels, crispr_estimates_vs) %>% label_conditions()
crispr_interference_estimates_by_control %>% print(n = 20)

# The contrasts behind the claim of the text: interference is strongest in ECOR-46 at 20 C. Weights are built from the
# condition names rather than their position, so that they follow the order emmeans uses
contrast_weights = function(plus, minus){
  assertthat::assert_that(all(c(plus, minus) %in% condition_levels), msg = paste("Well, no such condition:", plus, minus))
  as.numeric(condition_levels == plus) - as.numeric(condition_levels == minus)
}
# One table, so that the brackets of the panel are the contrasts that were tested and cannot drift from them
contrast_table = tribble(~contrast,                     ~plus,         ~minus,
                         "ECOR-46 vs BW25113, 20C",     "ECOR-46_20C", "BW25113_20C",
                         "ECOR-46, 20C vs 37C",         "ECOR-46_20C", "ECOR-46_37C",
                         "ECOR-46 20C vs BW25113 37C",  "ECOR-46_20C", "BW25113_37C")
crispr_interference_contrasts = contrast(crispr_interference_trends,
                                         method = set_names(map2(contrast_table$plus, contrast_table$minus, contrast_weights),
                                                            contrast_table$contrast),
                                         adjust = "BH") %>%
  summary(infer = TRUE) %>%
  as_tibble() %>%
  transmute(contrast, fold = exp(estimate), lo = exp(asymp.LCL), hi = exp(asymp.UCL), p = p.value)
crispr_interference_contrasts %>% print()

# Suppl.: every replicate -----

panel_replicates = crispr_interference_points %>%
  ggplot() +
  geom_hline(yintercept = 1, linetype = 2, linewidth = 0.5, colour = "grey50") +
  geom_boxplot(aes(x = construct, y = ratio), width = 0.5, fill = NA, outlier.shape = NA, colour = "grey70") +
  geom_point(aes(x = construct, y = ratio, colour = Batch, shape = zero), size = 1, position = position_jitter(width = 0.15, height = 0)) +
  facet_grid(Temperature ~ Strain) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 6), guide = "none") +   # open triangle: no colony on the plate
  scale_color_manual(values = batch_colors) +
  ylab("Efficiency relative to replicate empty vector") +
  xlab(NULL) +
  theme_minimal() +
  theme(text = element_text(size = 6), panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
panel_replicates

# Figure 5c -----

# The brackets of the manuscript panel, one per contrast of contrast_table, nested outwards from the shortest span
# to the longest, each carrying the BH-adjusted significance of that contrast. The x are on the log scale the panel
# is drawn on, so they are spaced by a factor rather than by a step.
label_of = with(crispr_interference_estimates, set_names(as.character(label), condition))
brackets = crispr_interference_contrasts %>%
  inner_join(contrast_table, by = "contrast") %>%
  mutate(y = match(label_of[plus], condition_order), yend = match(label_of[minus], condition_order)) %>%
  arrange(abs(yend - y)) %>%
  mutate(x = 1.35 * 1.28^(row_number() - 1), tick = x / 1.07,
         stars = significance_stars(p, none = "n.s."))   # 00-utilities/figure-helpers.R
assertthat::assert_that(!any(is.na(c(brackets$y, brackets$yend))),
                        msg = "Well, a contrast of contrast_table names a condition that Figure 5C does not draw")
brackets %>% select(contrast, y, yend, p, stars) %>% print()

# The two conditions the figure follows are coloured, as the manuscript panel has them, and the other two are grey:
# the same two colours as the strains of Figure 5B (example_strain_colors, 00-utilities)
condition_colours = c(setNames(example_strain_colors[c("BW25113", "ECOR-46")], c("BW25113:37C", "ECOR-46:20C")),
                      "ECOR-46:37C" = "grey40", "BW25113:20C" = "grey40")

panel_c = crispr_interference_estimates %>%
  ggplot() +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.2, colour = "grey50") +
  geom_pointrange(aes(y = label, x = fold, xmin = lo, xmax = hi, colour = label), orientation = "y", size = 0.2) +
  geom_segment(aes(x = x, xend = x, y = y, yend = yend), data = brackets, linewidth = 0.2) +
  geom_segment(aes(x = tick, xend = x, y = y, yend = y), data = brackets, linewidth = 0.2) +
  geom_segment(aes(x = tick, xend = x, y = yend, yend = yend), data = brackets, linewidth = 0.2) +
  geom_text(aes(x = x * 1.1, y = (y + yend) / 2, label = stars), data = brackets, size = 1.8, hjust = 0) +
  scale_colour_manual(values = condition_colours) +
  scale_x_log10(breaks = c(0.1, 0.2, 0.3, 0.5, 1)) +
  coord_cartesian(xlim = c(0.1, 3)) +   # zooms, unlike limits =, which drops data; the room is for the brackets
  xlab("Fold change (95% CI)") +
  ylab(NULL) +
  theme_minimal() +
  theme(text = element_text(size = 6), panel.grid.minor = element_blank(), legend.position = "none")
panel_c

# Save the panels for 00-utilities/figure-panels.R (C of Figure 5 and Suppl. Figure 15) -----

saveRDS(list(c = panel_c, replicates = panel_replicates), paste0(panels_dir, "panels-figure-5c.rds"))

# Write the tables -----

write_result_tables(list(model = crispr_model,
                         coefficients = crispr_interference_coefs,
                         controls = crispr_interference_controls,
                         estimates = crispr_interference_estimates,
                         estimates_by_control = crispr_interference_estimates_by_control,
                         contrasts = crispr_interference_contrasts),
                    crispr_file)   # 00-utilities: one sheet per table

# Suppl. Figure 15, the replicate-level points and the control plasmids the model is fitted on
write_tsv(crispr_interference_points, paste0(tables_dir, "suppl-15-crispr-replicates.tsv"))
