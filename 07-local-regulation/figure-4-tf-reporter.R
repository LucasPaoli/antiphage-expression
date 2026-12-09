# The goal of this script is to produce the TF reporter panels of Figure 4 (E to H, 00-utilities/figure-panels.R) and their standalone figure: (a) the ECOR-46 Dnd/Dpt island with the two tested TFs
# (AlpA, AgrB) and the two tested promoters (P_dndBCDE, P_dptFGH), with the co-expression of each TF with the island
# genes as a heatmap above the gene track (Picard-T, AT adjusted: 0-prep-TF-data.R coexpression_adjustment); (b) the basal activity of the 8 promoters across
# media (-aTc, medium vs LB); (c) the kinetics of the 4 ECOR-46 constructs in LB, -aTc vs +aTc; (d) for the 14
# constructs, the TF effect (+aTc vs -aTc, stationary) in each medium, with the promoters tested with each TF side by
# side; (e) for the trans TFs, the TF effect in LB against the co-expression prior (r of the TF with the system, median CLR
# of its genes, +/- 1 standard error), with the TF effect as mean +/- sd.
# Supplementary: native expression of the tested TFs across the Picard-T conditions (DESeq2 log2 FC in their strain, the
# contrasts of Figure 3g; 0-prep-TF-data.R tf_expression), i.e. whether the conditions change the TF itself.

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions


up_color = "#B0632F"
down_color = "#2E6E9E"
gene_colors = c("other" = "#CFCABF", "TF (tested)" = "#8E44AD", "dnd" = "#3F637F", "dpt" = "#6E8CA0")
condition_colors = c("-aTc" = "#9A9A9A", "+aTc" = "#C0653A")
medium_colors = c("LB" = "#7F7F7F", "LB+NaCl" = "#185460", "M9" = "#CA8258")
medium_labels = c("LB" = "LB", "LB+NaCl" = "LB + NaCl", "M9" = "M9 glucose")
island_labels = c("NILS44" = "Island\n(NILS44)", "BW25113" = "Island\n(BW25113)", "ECOR-46" = "Dnd/Dpt\n(two TUs)",
                  "ECOR-49" = "AbiE\n(lone)", "LM33" = "AspAB\n(lone)")   # order and labels of panels b, d: islands, a system on two TUs, lone systems (Figure 4)
flank_bp = 4500            # panel a shows the genes within 4.5 kb of the tested TFs and defense genes
exp_doubling_max_h = 1     # exponential phase in panel c: OD600 doubling time below 1 h


# gene_arrow(), the polygons of the gene track, is in 00-utilities/utilities.R

# Shared look of the bar panels (b, d)
theme_bars = theme_classic() +
  theme(text = element_text(size = 8), axis.title = element_text(size = 9),
        axis.text = element_text(size = 8, color = "black"),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3, color = "black"),
        axis.ticks.length = unit(0.5, "mm"),
        legend.position = "top", legend.text = element_text(size = 8), legend.key.size = unit(3, "mm"),
        plot.tag = element_text(size = 11))

# Load input data -----

constructs = read_result_table(tf_reporter_file, "constructs") %>%
  mutate(across(c(coexpression_r, coexpression_r_lo, coexpression_r_hi, coexpression_q, promoter_start, promoter_end,
                  TF_start, TF_end, gap_bp), as_number),
         target_loci = replace_na(as.character(target_loci), ""))
effects = read_result_table(tf_reporter_file, "effects") %>%
  mutate(across(c(effect, sd, n, p, q_BH, coexpression_r), as_number))
baseline = read_result_table(tf_reporter_file, "baseline") %>%
  mutate(across(c(log2_FC, sd, n, p, q_BH), as_number))
stationary = read_result_table(tf_reporter_file, "stationary") %>%
  mutate(across(c(GFP_OD, OD600, rep), as_number))
kinetics = read_result_table(tf_reporter_file, "kinetics_ecor46") %>%
  mutate(across(c(cycle, time_h, GFP_OD_mean, GFP_OD_sd, OD600_mean, n_wells), as_number))
locus = read_result_table(tf_reporter_file, "ecor46_locus") %>%
  mutate(across(c(start, end), as_number))
# The co-expression option of constructs, effects and ecor46_corr (0-prep-TF-data.R coexpression_adjustment), for the labels
coexpression_shown = read_result_table(tf_reporter_file, "coexpression_options") %>% filter(as.logical(shown)) %>% distinct(method, adjustment)
assertthat::assert_that(nrow(coexpression_shown) == 1, msg = "Well, not one co-expression option shown in coexpression_options")
coexpression_label = ifelse(coexpression_shown$adjustment == "raw", "", paste0(" (", str_remove(coexpression_shown$adjustment, "usted$"), ".)"))   # e.g. " (AT adj.)"
coexpression_symbol = c("pearson" = "r", "spearman" = "rho")[[coexpression_shown$method]]
prior_test_method = coexpression_shown$method   # panel e: the correlation of prior and effect, with the method of the prior
coexp = read_result_table(tf_reporter_file, "ecor46_corr") %>%
  mutate(corr = as_number(corr))
tf_expression = read_result_table(tf_reporter_file, "tf_expression") %>%
  mutate(across(c(log2_FC, padj), as_number))

assertthat::assert_that(nrow(constructs) == 14, nrow(effects) == 14, all(stationary$island %in% names(island_labels)),
                        all(stationary$medium %in% names(medium_labels)))

# Process the input data -----

# Panel a: genes within flank_bp of the tested TFs and defense genes, with the co-expression of each TF with each gene
ecor46_tfs = constructs %>%
  filter(TF_locus_tag %in% locus$Geneid) %>%
  distinct(TF, TF_locus_tag) %>%
  mutate(row_label = paste0(TF, " (TF_", str_extract(TF_locus_tag, "\\d+$"), ")"),
         y = 2.05 + rank(desc(TF)) - 1)                     # AgrB on top; the lower row clear of the promoter labels
core = locus %>% filter(role != "other") %>% summarize(start = min(start), end = max(end))

locus = locus %>%
  filter(start >= core$start - flank_bp, end <= core$end + flank_bp) %>%
  left_join(ecor46_tfs %>% select(Geneid = TF_locus_tag, TF), by = "Geneid") %>%
  mutate(gene_class = case_when(role == "defense" ~ str_sub(gene_name, 1, 3), TRUE ~ role),
         gene_label = case_when(role == "defense" ~ gene_name,
                                role == "TF (tested)" ~ str_replace(TF, "^.", tolower)),
         mid = (start + end) / 2)
locus %>% group_by(gene_class) %>% summarize(n = n(), span_kb = (max(end) - min(start)) / 1000) %>% print()

window_start = min(locus$start)
window_bp = max(locus$end) - window_start
head_bp = 0.02 * window_bp

gene_polygons = locus %>%
  select(Geneid, start, end, strand, gene_class) %>%
  mutate(poly = pmap(list(start, end, strand), gene_arrow, head_bp = head_bp)) %>%
  unnest(poly)

promoters_a = locus %>%
  filter(role == "defense", !is.na(tested_promoter)) %>%
  mutate(tss = if_else(strand == "+", start, end),
         direction = if_else(strand == "+", 1, -1))

coexp = locus %>%
  select(Geneid, start, end) %>%
  crossing(ecor46_tfs %>% select(TF, y)) %>%
  left_join(coexp, by = c("Geneid", "TF"))                  # the TF with itself is NA
coexp %>% group_by(TF) %>% summarize(n = sum(!is.na(corr)), min = min(corr, na.rm = TRUE), max = max(corr, na.rm = TRUE))

# Systems behind the prior (target_loci of the constructs sheet): one box per TF row and tested promoter
prior_spans = constructs %>%
  filter(TF_locus_tag %in% ecor46_tfs$TF_locus_tag) %>%
  select(TF, promoter, target_loci) %>%
  separate_rows(target_loci, sep = ";") %>%
  mutate(Geneid = str_trim(target_loci)) %>%
  inner_join(locus %>% select(Geneid, start, end), by = "Geneid") %>%
  group_by(TF, promoter) %>%
  summarize(start = min(start), end = max(end), n_genes = n(), .groups = "drop") %>%
  left_join(ecor46_tfs %>% select(TF, y), by = "TF")
prior_spans %>% print()
assertthat::assert_that(nrow(prior_spans) == 4, msg = "target_loci missing for an ECOR-46 construct")

# Panel b: basal promoter activity, log2(medium / LB) in the -aTc wells, per construct and replicate (pooled per promoter)
baseline_reps = stationary %>%
  filter(condition == "-aTc") %>%
  group_by(island, promoter, TF, pcw, medium, rep) %>%
  summarize(GFP_OD = mean(GFP_OD), .groups = "drop") %>%
  pivot_wider(names_from = medium, values_from = GFP_OD) %>%
  pivot_longer(c(`LB+NaCl`, M9), names_to = "medium", values_to = "GFP_OD_medium") %>%
  mutate(log2_FC = log2(GFP_OD_medium / LB))

# Sanity check: the replicate means are the ones of the baseline sheet (one value per promoter)
baseline_reps %>% group_by(island, promoter, medium) %>% summarize(log2_FC = mean(log2_FC), .groups = "drop") %>%
  left_join(baseline %>% select(island, promoter, medium, log2_FC_sheet = log2_FC), by = c("island", "promoter", "medium")) %>%
  with(assertthat::assert_that(max(abs(log2_FC - log2_FC_sheet)) < 1e-6))

baseline_b = baseline %>%
  mutate(island = factor(island, levels = names(island_labels)),
         medium = factor(medium, levels = names(medium_colors)),
         significance = if_else(q_BH < 0.05, "q < 0.05", "not significant"))
baseline_reps = baseline_reps %>%
  mutate(island = factor(island, levels = names(island_labels)),
         medium = factor(medium, levels = names(medium_colors)))
baseline_b %>% select(island, promoter, TFs, medium, log2_FC, sd, n, q_BH) %>% arrange(medium, island) %>% print(n = 30)

# Panel c: kinetics of the 4 ECOR-46 constructs in LB
# One point per cycle: rows of the same cycle (replicate plates read a fraction of a second apart) are pooled, weighted
# by n_wells. No-op once kinetics_ecor46 is summarized per cycle in the prep script.
kinetics = kinetics %>%
  group_by(promoter, TF, pcw, condition, cycle) %>%
  summarize(time_h = min(time_h),
            n = sum(n_wells),
            GFP_OD = sum(n_wells * GFP_OD_mean) / n,
            GFP_OD_sd = sqrt((sum((n_wells - 1) * GFP_OD_sd^2) + sum(n_wells * (GFP_OD_mean - GFP_OD)^2)) / (n - 1)),
            OD600 = sum(n_wells * OD600_mean) / n,
            .groups = "drop") %>%
  mutate(condition = factor(condition, levels = names(condition_colors)),
         TF = factor(TF, levels = c("AgrB", "AlpA")))

# Growth phases: exponential = OD600 doubling time below exp_doubling_max_h (mean of the 8 series), stationary = last
# 3 cycles (the window averaged in the stationary sheet, used in panels b, d and e)
growth = kinetics %>%
  group_by(cycle) %>%
  summarize(time_h = mean(time_h), OD600 = mean(OD600), .groups = "drop") %>%
  mutate(doubling_h = (time_h - lag(time_h)) * log(2) / log(OD600 / lag(OD600)),
         interval_start = lag(time_h))
growth %>% select(cycle, time_h, OD600, doubling_h) %>% print(n = 20)

growth_phases = bind_rows(
  growth %>% filter(doubling_h > 0, doubling_h < exp_doubling_max_h) %>%
    summarize(phase = "exponential", xmin = min(interval_start), xmax = max(time_h)),
  growth %>% slice_max(cycle, n = 3) %>%
    summarize(phase = "stationary", xmin = min(time_h), xmax = max(time_h))) %>%
  mutate(fill = c("grey96", "grey88"),
         label_x = if_else(phase == "stationary", xmax, (xmin + xmax) / 2),   # stationary: right-aligned, at the panel edge
         label_hjust = if_else(phase == "stationary", 1, 0.5))
growth_phases %>% print()

# Panel d: TF effect (+aTc / -aTc) per construct and medium, from the replicate means of the technical wells
per_rep = stationary %>%
  group_by(island, promoter, TF, pcw, medium, condition, rep) %>%
  summarize(GFP_OD = mean(GFP_OD), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = GFP_OD) %>%
  mutate(log2_FC = log2(`+aTc` / `-aTc`))

# BH within each medium (14 constructs), so that the LB values are those of the effects sheet
tf_effects = per_rep %>%
  group_by(island, promoter, TF, pcw, medium) %>%
  summarize(effect = mean(log2_FC), sd = sd(log2_FC), n = n(), p = t.test(log2_FC)$p.value, .groups = "drop") %>%
  group_by(medium) %>%
  mutate(q_BH = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  mutate(significant = q_BH < 0.05)

# Sanity check: the LB effects and q-values are the ones of the effects sheet
tf_effects %>% filter(medium == "LB") %>%
  left_join(effects %>% select(pcw, effect_sheet = effect, q_sheet = q_BH), by = "pcw") %>%
  with(assertthat::assert_that(max(abs(effect - effect_sheet)) < 1e-6, max(abs(q_BH - q_sheet)) < 1e-6))

tf_effects %>% select(medium, island, promoter, TF, effect, sd, q_BH, significant) %>% arrange(medium, island, promoter) %>% print(n = 50)
tf_effects %>% group_by(medium) %>% summarize(n = n(), up = sum(significant & effect > 0), down = sum(significant & effect < 0))

# One facet per TF (nested in its island: same name in two strains = two different genes), one slot per promoter
# tested with that TF, three bars (media) per promoter
tf_effects_d = tf_effects %>%
  mutate(island = factor(island, levels = names(island_labels)),
         medium = factor(medium, levels = names(medium_colors)),
         significance = if_else(significant, "q < 0.05", "not significant"))
per_rep_d = per_rep %>%
  mutate(island = factor(island, levels = names(island_labels)),
         medium = factor(medium, levels = names(medium_colors)))

# Columns of panel d (one per island and TF, in the order of the facets) and of panel b (one per island), so that the
# islands of the two panels align in Figure 4 while b has one slot per promoter. The TFs of an island touch (no gap,
# their strips separate them), so that an island's width is the sum of its TF columns in x units: a discrete axis of n
# promoters spans n - 1 + 2 * expansion. One-promoter columns get a wider expansion (room for the TF name, e.g. HTH1670).
# Panel b: one column per island, its expansion set so that it spans the same x units, i.e. bars of the same width.
island_gap_mm = 4
d_columns = tf_effects_d %>%
  distinct(island, TF, promoter) %>%
  count(island, TF, name = "n_promoters") %>%
  arrange(island, TF) %>%
  mutate(expand = if_else(n_promoters == 1, 1, 0.6),
         units = n_promoters - 1 + 2 * expand,
         gap_mm = if_else(island != lead(island), island_gap_mm, 0))
b_columns = baseline_b %>%
  distinct(island, promoter) %>%
  count(island, name = "n_promoters") %>%
  left_join(d_columns %>% group_by(island) %>% summarize(units = sum(units)), by = "island") %>%
  arrange(island) %>%
  mutate(expand = (units - (n_promoters - 1)) / 2)
assertthat::assert_that(identical(as.character(b_columns$island), as.character(unique(d_columns$island))),
                        msg = "Well, panels b and d do not have the same islands")
d_gaps = head(d_columns$gap_mm, -1)   # one gap fewer than columns
d_scales = map(d_columns$expand, ~ scale_x_discrete(expand = expansion(add = .x)))   # facet order
b_scales = map(b_columns$expand, ~ scale_x_discrete(expand = expansion(add = .x)))

# Panel e: TF effect in LB against the co-expression prior, trans TFs only: a cis TF is likely co-transcribed with the
# system it regulates, so its co-expression is not informative of the regulation
prior_vs_effect = effects %>%
  filter(cis_trans == "trans") %>%
  select(pcw, island, promoter, TF, effect, sd, n, q_BH) %>%
  left_join(constructs %>% select(pcw = pCW, prior_r = coexpression_r, prior_lo = coexpression_r_lo,
                                  prior_hi = coexpression_r_hi, prior_q = coexpression_q), by = "pcw") %>%
  filter(!is.na(prior_r)) %>%
  mutate(significance = if_else(q_BH < 0.05, "q < 0.05", "not significant"),
         label = paste0(TF, " / ", str_remove(promoter, "^P_")),
         concordant = sign(effect) == sign(prior_r))
prior_test = cor.test(prior_vs_effect$prior_r, prior_vs_effect$effect, method = prior_test_method)
prior_vs_effect %>% arrange(prior_r) %>% print()
prior_vs_effect %>% filter(q_BH < 0.05) %>% summarize(n = n(), concordant = sum(concordant)) %>% print()
prior_test %>% print()

# Generate the plots -----

# Panel a: co-expression heatmap (top) + gene track (bottom), on the genomic coordinates
panel_a = ggplot() +
  geom_rect(aes(xmin = start, xmax = end, ymin = y - 0.45, ymax = y + 0.45, fill = corr),
            color = "white", linewidth = 0.3, data = coexp) +
  geom_rect(aes(xmin = start, xmax = end, ymin = y - 0.45, ymax = y + 0.45),
            fill = NA, color = "black", linewidth = 0.5, data = prior_spans) +
  geom_text(aes(x = label_x, y = y, label = row_label),
            hjust = 1, size = 7 / .pt, fontface = "bold", data = ecor46_tfs %>% mutate(label_x = window_start - 0.015 * window_bp)) +
  geom_polygon(aes(x = x, y = y, group = Geneid), fill = gene_colors[gene_polygons$gene_class],
               color = "grey25", linewidth = 0.2, data = gene_polygons) +
  geom_text(aes(x = mid, y = 0, label = gene_label), color = "white", fontface = "italic", size = 6 / .pt,
            data = locus %>% filter(role == "defense")) +
  geom_text(aes(x = mid, y = -0.5, label = gene_label), color = gene_colors[["TF (tested)"]], fontface = "italic",
            vjust = 1, size = 6 / .pt, data = locus %>% filter(role == "TF (tested)")) +
  geom_segment(aes(x = tss, xend = tss, y = 0.52, yend = 0.96), linewidth = 0.3, data = promoters_a) +
  geom_segment(aes(x = tss, xend = arrow_end, y = 0.96, yend = 0.96), linewidth = 0.3,
               arrow = arrow(length = unit(0.6, "mm"), type = "closed"), data = promoters_a %>% mutate(arrow_end = tss + direction * head_bp)) +
  geom_text(aes(x = label_x, y = 1.08, label = tested_promoter),
            vjust = 0, size = 6 / .pt, fontface = "bold", data = promoters_a %>% mutate(label_x = tss + direction * head_bp / 2)) +
  scale_fill_gradient2(low = down_color, mid = "#F7F7F7", high = up_color, midpoint = 0, limits = c(-1, 1),
                       na.value = "grey88", name = paste0("co-expr. ", coexpression_symbol, str_replace(coexpression_label, "^ ", "\n"))) +
  scale_x_continuous(labels = function(b) b / 1000) +
  coord_cartesian(xlim = c(window_start - 0.2 * window_bp, window_start + 1.02 * window_bp),   # room for the TF row labels
                  ylim = c(-1.2, 4.25), expand = FALSE, clip = "off") +
  xlab("ECOR-46 contig_2 (kb)") +
  labs(tag = "a") +
  theme_void() +
  theme(axis.line.x = element_line(linewidth = 0.3),
        axis.ticks.x = element_line(linewidth = 0.3),
        axis.ticks.length.x = unit(0.5, "mm"),
        axis.text.x = element_text(size = 6, margin = margin(t = 2)),
        axis.title.x = element_text(size = 7, margin = margin(t = 3)),
        plot.margin = margin(5.5, 5.5, 8, 5.5),
        legend.position = "right", legend.justification = "top",
        legend.title = element_text(size = 8), legend.text = element_text(size = 8),
        legend.key.width = unit(3, "mm"), legend.key.height = unit(3.2, "mm"),
        plot.tag = element_text(size = 11))

# Facets of panel d: island, then TF (one column per TF, one slot per construct); panel b: island (one slot per promoter)
tf_facets = ggh4x::facet_nested(~ island + TF, scales = "free_x", space = "free_x",
                                labeller = labeller(island = as_labeller(island_labels)),   # lookup stored in the plot
                                strip = ggh4x::strip_nested(
                                  background_x = ggh4x::elem_list_rect(fill = c("black", "grey86"), colour = c("white", "white"),
                                                                       linewidth = c(0.7, 0.4)),
                                  text_x = ggh4x::elem_list_text(colour = c("white", "grey15"), face = c("bold", "bold"),
                                                                 size = c(6, 5.5),
                                                                 margin = list(margin(1.5, 1, 1.5, 1), margin(1.5, 0.5, 1.5, 0.5))),   # thin strips
                                  by_layer_x = TRUE))
island_facets = function(strips = TRUE) ggh4x::facet_nested(~ island, scales = "free_x", space = "free_x",
  labeller = labeller(island = as_labeller(island_labels)),
  strip = if (strips) ggh4x::strip_nested(background_x = ggh4x::elem_list_rect(fill = "black", colour = "white", linewidth = 0.7),
                                          text_x = ggh4x::elem_list_text(colour = "white", face = "bold", size = 6,
                                                                         margin = list(margin(1.5, 1, 1.5, 1))))
          else ggh4x::strip_nested())

# Panel b: basal promoter activity across media (bars, mean; points, replicates of the constructs sharing the promoter)
panel_b_layers = ggplot(mapping = aes(x = promoter)) +
  geom_hline(yintercept = 0, color = "grey55", linewidth = 0.4) +
  geom_col(aes(y = log2_FC, fill = medium, alpha = significance), width = 0.8,
           position = position_dodge(width = 0.85), data = baseline_b) +
  geom_point(aes(y = log2_FC, group = interaction(pcw, rep, medium)), size = 0.5, color = "grey15",
             position = position_dodge(width = 0.85), data = baseline_reps) +   # left / right half: the two media
  scale_fill_manual(values = medium_colors, labels = medium_labels, limits = names(medium_colors), name = NULL) +   # the legend of panel d
  scale_alpha_manual(values = c("q < 0.05" = 1, "not significant" = 0.3), breaks = c("q < 0.05", "not significant"),
                     name = NULL) +
  xlab(NULL) +
  ylab(expression("Promoter activity, log"[2] * "(medium / LB)")) +
  guides(fill = guide_legend(order = 1), alpha = guide_legend(order = 2, override.aes = list(fill = "grey30"))) +
  labs(tag = "b") +
  theme_bars +
  theme(panel.spacing.x = unit(island_gap_mm, "mm"), legend.box.spacing = unit(1, "mm"))
panel_b = panel_b_layers + island_facets() + ggh4x::facetted_pos_scales(x = b_scales)

# Panel c: kinetics of the 4 ECOR-46 constructs in LB, mean +/- sd of the wells, with the growth phases
panel_c = kinetics %>%
  ggplot() +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = growth_phases$fill[1],
            data = growth_phases[1, ]) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = growth_phases$fill[2],
            data = growth_phases[2, ]) +
  geom_text(aes(x = label_x, y = Inf, label = phase, hjust = label_hjust), vjust = 1.5, size = 6 / .pt, color = "grey40",
            data = growth_phases %>% mutate(TF = factor("AgrB", levels = levels(kinetics$TF)), promoter = "P_dndBCDE")) +
  geom_ribbon(aes(x = time_h, ymin = (GFP_OD - GFP_OD_sd) / 1000, ymax = (GFP_OD + GFP_OD_sd) / 1000, fill = condition),
              alpha = 0.2) +
  geom_line(aes(x = time_h, y = GFP_OD / 1000, color = condition), linewidth = 0.5) +
  facet_grid(TF ~ promoter, scales = "free_y") +
  scale_color_manual(values = condition_colors) +
  scale_fill_manual(values = condition_colors) +
  scale_x_continuous(breaks = seq(0, 12, 3)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +   # headroom: the phase labels clear of the curves
  xlab("Time (h)") +
  ylab(expression("GFP/OD (×" * 10^3 * ")")) +
  labs(tag = "c") +
  theme_classic() +
  theme(text = element_text(size = 8), axis.title = element_text(size = 9),
        axis.text = element_text(size = 8, color = "black"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3, color = "black"),
        axis.ticks.length = unit(0.5, "mm"),
        strip.background = element_blank(), strip.text = element_text(size = 8, face = "bold"),
        panel.spacing = unit(1.6, "mm"),
        legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 8),
        legend.key.size = unit(3, "mm"),
        plot.tag = element_text(size = 11))

# Panel d: TF effect per medium (bars, mean of 3 biological replicates; points, replicates)
panel_d = ggplot(mapping = aes(x = promoter)) +
  geom_hline(yintercept = 0, color = "grey55", linewidth = 0.4) +
  geom_col(aes(y = effect, fill = medium, alpha = significance), width = 0.8,
           position = position_dodge(width = 0.85), data = tf_effects_d) +
  geom_point(aes(y = log2_FC, group = interaction(rep, medium)), size = 0.5, color = "grey15",
             position = position_dodge(width = 0.85), data = per_rep_d) +
  tf_facets +
  ggh4x::facetted_pos_scales(x = d_scales) +
  scale_fill_manual(values = medium_colors, labels = medium_labels, name = NULL) +
  scale_alpha_manual(values = c("q < 0.05" = 1, "not significant" = 0.3), breaks = c("q < 0.05", "not significant"),
                     name = NULL) +
  xlab(NULL) +
  ylab(expression("TF effect, log"[2] * "(+aTc / -aTc)")) +
  guides(fill = guide_legend(order = 1), alpha = guide_legend(order = 2, override.aes = list(fill = "grey30"))) +
  labs(tag = "d") +
  theme_bars +
  theme(panel.spacing.x = unit(d_gaps, "mm"))

# Panel e: TF effect in LB against the co-expression prior; shaded = sign of the effect predicted by the prior
panel_e = prior_vs_effect %>%
  ggplot(aes(x = prior_r, y = effect)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = "grey95") +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = "grey95") +
  geom_hline(yintercept = 0, color = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey55", linewidth = 0.3) +
  geom_segment(aes(x = prior_r, xend = prior_r, y = effect - sd, yend = effect + sd, alpha = significance),
               linewidth = 0.3) +
  geom_segment(aes(x = prior_lo, xend = prior_hi, y = effect, yend = effect, alpha = significance), linewidth = 0.3) +
  geom_point(aes(alpha = significance), size = 1.2) +
  ggrepel::geom_text_repel(aes(label = label, alpha = significance), size = 5 / .pt, segment.size = 0.2,
                           segment.color = "grey60", min.segment.length = 0.2, box.padding = 0.35, force = 2,
                           max.overlaps = Inf, seed = 1) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.02, vjust = -0.6, size = 6 / .pt,   # bottom right: the empty quadrant
           label = sprintf("%s %s = %.2f, p = %.2g (n = %d)", str_to_title(prior_test_method), coexpression_symbol, prior_test$estimate, prior_test$p.value,
                           nrow(prior_vs_effect))) +
  scale_alpha_manual(values = c("q < 0.05" = 1, "not significant" = 0.3), breaks = c("q < 0.05", "not significant"),
                     name = NULL) +
  scale_x_continuous(limits = c(-1, 1)) +
  xlab(paste0("Co-expression with the system, ", coexpression_symbol, coexpression_label)) +
  ggtitle("trans TFs") +
  ylab(expression("TF effect in LB, log"[2] * "(+aTc / -aTc)")) +
  labs(tag = "e") +
  theme_classic() +
  theme(text = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 8, color = "black"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3, color = "black"),
        axis.ticks.length = unit(0.5, "mm"),
        legend.position = "top", legend.text = element_text(size = 8), legend.key.size = unit(3, "mm"),
        plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
        plot.tag = element_text(size = 11))

# The panels as Figure 4 shows them -----

# b_no_strips: panel b without its strips, drawn under the TF effects in Figure 4 (same islands, the strips of the
# panel above read for both)
panel_b_no_strips = panel_b_layers + island_facets(strips = FALSE) + ggh4x::facetted_pos_scales(x = b_scales) +
  theme(strip.text = element_blank(), strip.background = element_blank())

# What the figure, and not the panel on its own, calls for: the title of the locus panel, the axis titles of the two
# plots of panel G, and the guides that the panels next to them already carry
panel_a = panel_a + ggtitle("ECOR-46 Dnd/Dpt: one defense system on two TUs")
panel_d = panel_d + xlab(NULL) +
  ylab(expression(atop("TF effect,", "log"[2] * "(+aTc / -aTc)"))) +
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm"))
panel_b_no_strips = panel_b_no_strips + ggtitle("Promoter activity, TF off") +
  ylab(expression(atop("Promoter activity,", "log"[2] * "(medium / LB)"))) +
  guides(fill = "none", alpha = "none")   # the media and the shading are in the legend of the plot above it
panel_e = panel_e + guides(alpha = "none", colour = "none", fill = "none", shape = "none")

# Assemble: a / b + c / d + e
row_bc = wrap_elements(full = panel_b) + wrap_elements(full = panel_c) + plot_layout(widths = c(0.45, 0.55))
row_de = wrap_elements(full = panel_d) + wrap_elements(full = panel_e) + plot_layout(widths = c(0.68, 0.32))
wrap_elements(full = panel_a) / wrap_elements(full = row_bc) / wrap_elements(full = row_de) +
  plot_layout(heights = c(150, 260, 270))

ggsave(paste0(qc_dir, "tf-reporter.pdf"), height = 700 / 72, width = 756 / 72, unit = "in")

# Supplementary: native TF expression across conditions -----

# One column per tested TF, grouped by island as panel d of Figure 4; one row per DESeq2 contrast of Figure 3g, in its
# layout (conditions as rows, top to bottom; each medium vs LB 37°C within a growth phase; overnight vs exponential
# within a medium); log2 FC, framed when padj < 0.05
tf_native = tf_expression %>%
  mutate(island = factor(island, levels = names(island_labels)),
         TF = factor(TF, levels = sort(unique(TF))),
         comparison = factor(comparison, levels = deseq2_comparison_levels),
         medium = factor(medium, levels = rev(names(deseq2_medium_labels)), labels = rev(deseq2_medium_labels)),   # top to bottom as Figure 3g
         significant = !is.na(padj) & padj < 0.05)
tf_native %>% filter(significant) %>% select(island, TF, comparison, medium, log2_FC, padj) %>% arrange(island, TF) %>% print(n = 100)
tf_native_limit = max(2, ceiling(max(abs(tf_native$log2_FC), na.rm = TRUE)))
suppl_tf_native = tf_native %>%
  ggplot(aes(x = TF, y = medium)) +
  geom_tile(aes(fill = log2_FC), colour = "white", linewidth = 0.4) +
  geom_tile(colour = "black", fill = NA, linewidth = 0.5, data = function(d) filter(d, significant)) +
  geom_text(aes(label = sprintf("%.1f", log2_FC)), size = 5 / .pt) +
  facet_grid(comparison ~ island, scales = "free", space = "free", labeller = labeller(island = as_labeller(island_labels))) +
  scale_fill_gradient2(low = down_color, mid = "white", high = up_color, limits = c(-tf_native_limit, tf_native_limit),
                       name = expression("log"[2] * " FC")) +
  labs(x = NULL, y = NULL, subtitle = "Native expression of the tested TFs (Picard-T DESeq2, framed: padj < 0.05); media vs LB 37°C, phases: ON vs Expo") +
  theme_minimal() +
  theme(text = element_text(size = 7), panel.grid = element_blank(),
        strip.text.y = element_text(face = "bold"), strip.text.x = element_text(face = "bold"),
        plot.subtitle = element_text(size = 7), legend.key.width = unit(3, "mm"))
suppl_tf_native

# Save the panels for 00-utilities/figure-panels.R (E, F, G and H of Figure 4, and Suppl. Figure 13) -----

# Aesthetics read columns of the layer data only (no variable of this script), so that the saved panels draw in another
# session; checked by drawing each panel, strips and legends included (ggplotGrob), in a fresh R session
saveRDS(list(a = panel_a, b = panel_b, c = panel_c, d = panel_d, e = panel_e, b_no_strips = panel_b_no_strips,
             b_native = suppl_tf_native),
        paste0(panels_dir, "panels-tf.rds"))
fresh_check = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(sprintf(
  "suppressMessages(library(tidyverse)); for (p in readRDS('%s')) invisible(ggplotGrob(p)); cat('panels ok')", paste0(panels_dir, "panels-tf.rds")))),
  stdout = TRUE, stderr = TRUE))
assertthat::assert_that(any(grepl("panels ok", fresh_check)), msg = paste(c("Well, a saved panel does not draw in a fresh session:", fresh_check), collapse = "\n"))

# Write the tables -----

# The constructs and the effects were written here as column subsets of the "constructs" and "effects" sheets of
# main-04efgh-tf-reporter.xlsx, which 00-utilities/print-statistics.R reads directly. Read those sheets instead.

# Suppl. Figure 13, the native expression of the tested TFs across the conditions
tf_native %>% select(island, TF, TF_locus_tag, comparison, medium, log2_FC, padj, significant) %>%
  arrange(island, TF, comparison) %>%
  write_tsv(paste0(tables_dir, "suppl-13-tf-native-expression.tsv"))