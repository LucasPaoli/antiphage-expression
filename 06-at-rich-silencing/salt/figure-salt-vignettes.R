# The goal of this script is to test whether the salt induction (and M9 repression) of defense systems in Picard-T is
# an H-NS-mediated physiological response (0-prep-salt-vignettes.R, with the K-12 knockouts of 0-prep-hns.R), and to
# check it in the salt experiments of the iModulons compendia:
#   a. Picard-T: defense systems follow the AT-rich genes across conditions (median log2 FC per strain, condition and
#      growth phase vs LB 37 °C)
#   b. GC content deciles: median log2 FC in each condition (Picard-T, per phase) and iModulons salt contrast; as the
#      knockouts (06-at-rich-silencing/hns-knockouts, panel a), salt should raise the AT-rich genes and M9 lower them
#   c. genome-wide similarity to the H-NS knockout: Spearman rho between the genes' log2 FC in a condition and in the
#      K-12 knockouts (Fis knockout as control), per strain
#   d. H-NS markers: H-NS signature (genes derepressed in both H-NS knockouts), control signature (Fis knockout), hns,
#      stpA and leuO (an H-NS antagonist: induced, it relieves silencing without hns or stpA themselves changing),
#      log2 FC per strain
#   e. defense systems: log2 FC in salt and M9 against their GC content (percentile in their genome)
#   f. S. albidoflavus NaCl series (MSG medium, 1-7% NaCl, relative to 1%): defense systems and salt-responsive genes (ectoine genes)
# The table of vignette candidates (a defense system responds to a condition beyond the genes of its GC content decile
# and co-varies with a gene set that responds the same way; 0-prep-gene-sets.R) is printed.

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

vignettes_file = paste0(tables_dir, "main-03jn-salt.xlsx")   # written by 0-prep-salt-vignettes.R
genesets_file = paste0(tables_dir, "GENE-SETS.xlsx")   # written by 0-prep-gene-sets.R

min_log2fc = 1          # defense system response
max_p = 0.05
gc_matched_tail = 2.5   # beyond the 2.5th or 97.5th percentile of the genes of the same GC decile
min_corr = 0.5          # co-varying gene set (raw, expression-matched percentile >= 99)
min_percentile = 99
min_set_log2fc = 0.5


condition_colors = c("LB + 10g/L NaCl" = "#185460", "LB 20\u00b0C" = "#619EBD", "LB pH 5,25" = "#CA8258", "LB pH 8,75" = "#FBB7A0", "M9 +2% glucose" = "#6B7B3C")   # \u00b0 = degree sign

# Load input data -----

picard_systems = read_result_table(vignettes_file, "picard_systems") %>% mutate(across(c(log2fc, p, percentile, gc_matched_percentile), as_number))
picard_sets = read_result_table(vignettes_file, "picard_sets") %>% mutate(across(c(log2fc, p), as_number))
salt_systems = read_result_table(vignettes_file, "salt_systems") %>% mutate(across(c(value, percentile, p), as_number))
salt_profiles = read_result_table(vignettes_file, "salt_series_profiles") %>% mutate(across(c(nacl_percent, clr), as_number))
salt_top = read_result_table(vignettes_file, "salt_top_genes") %>% mutate(value = as_number(value))
system_sets = read_result_table(genesets_file, "system_sets") %>% shown_option() %>% filter(dataset == "Picard-T", adjustment == "raw") %>%
  mutate(across(c(corr, background_percentile, matched_percentile), as_number))
genesets = read_result_table(genesets_file, "genesets") %>% filter(dataset == "Picard-T")
hns_similarity = read_result_table(vignettes_file, "hns_similarity") %>% mutate(rho = as_number(rho))
hns_markers = read_result_table(vignettes_file, "hns_markers") %>% mutate(across(c(log2fc, p, percentile), as_number))
gc_response = read_result_table(vignettes_file, "gc_decile_response") %>% mutate(across(c(gc_median, log2fc), as_number))
picard_systems = picard_systems %>% mutate(across(c(gc_percentile, hns_log2fc), as_number))
salt_systems = salt_systems %>% mutate(gc_percentile = as_number(gc_percentile))

# Process the input data -----

# Defense systems per condition and phase: median log2 FC, share up, and position among the genes of the same GC decile
picard_systems %>%
  group_by(condition, phase) %>%
  summarize(n = n(), median_log2fc = median(log2fc), share_up = mean(log2fc > 0), n_up = sum(log2fc > min_log2fc & p < max_p), n_down = sum(log2fc < -min_log2fc & p < max_p),
            median_percentile = median(percentile), median_gc_matched_percentile = median(gc_matched_percentile), .groups = "drop")

# AT-rich genes (GC decile 1) vs GC-rich genes (decile 10), same contrasts
at_fc = picard_sets %>% filter(set_id %in% c(-1, -10)) %>% mutate(set = ifelse(set_id == -1, "AT-rich", "GC-rich")) %>%
  select(genome, set, phase, condition, log2fc) %>% spread(set, log2fc)
at_fc %>% group_by(condition, phase) %>% summarize(median_at = median(`AT-rich`), median_gc = median(`GC-rich`), share_at_up = mean(`AT-rich` > 0), .groups = "drop")

per_strain = picard_systems %>%
  group_by(genome, condition, phase) %>% summarize(median_defense = median(log2fc), .groups = "drop") %>%
  inner_join(at_fc, by = c("genome", "condition", "phase"))
cor.test(per_strain$`AT-rich`, per_strain$median_defense, method = "spearman")

# Same question per defense system (suppl. text): the median over the systems of a strain (panel a) dilutes the response
# of the systems that follow the AT-rich genes with those that do not. Does a system follow the AT-rich genes more when it
# is AT-rich itself? GC content as the percentile of the system among the genes of its genome (0 = most AT-rich).
#   1. per system: Spearman rho between its log2 FC and that of the AT-rich genes across the contrasts of its strain
#      (conditions x phases), then rho against the system's GC percentile
#   2. mixed model on all system x contrast points: log2 FC ~ AT-rich log2 FC x GC percentile + phase, random intercept
#      and AT-rich slope per system, nested in strain (nlme, shipped with R); the interaction tests whether the coupling
#      decreases with the GC content of the system
system_points = picard_systems %>%
  inner_join(at_fc %>% select(genome, phase, condition, at_rich = `AT-rich`), by = c("genome", "phase", "condition")) %>%
  mutate(gc_rank = gc_percentile / 100, phase = factor(phase))
system_rho = system_points %>%
  group_by(genome, defense_system, gc_percentile) %>%
  filter(n() >= 5) %>%   # contrasts with both a condition and LB 37 °C
  summarize(n_contrasts = n(), rho = cor(log2fc, at_rich, method = "spearman"), .groups = "drop")
system_rho %>% summarize(n_systems = n(), median_rho = median(rho, na.rm = TRUE), share_positive = mean(rho > 0, na.rm = TRUE))
cor.test(system_rho$gc_percentile, system_rho$rho, method = "spearman", exact = FALSE)
system_rho %>% mutate(gc_class = ifelse(gc_percentile < 20, "AT-rich systems (GC percentile < 20)", "other systems")) %>%
  group_by(gc_class) %>% summarize(n = n(), median_rho = median(rho, na.rm = TRUE), .groups = "drop")

fit_model = function(random) nlme::lme(log2fc ~ at_rich * gc_rank + phase, random = random, data = system_points,
                                       control = nlme::lmeControl(opt = "optim"), na.action = na.omit)
model = tryCatch(fit_model(list(genome = ~ 1, defense_system = ~ at_rich)), error = function(e){
  warning("random slopes did not converge, random intercepts only: ", conditionMessage(e))
  fit_model(list(genome = ~ 1, defense_system = ~ 1))
})
model_table = as_tibble(summary(model)$tTable, rownames = "term") %>%
  rename(estimate = Value, std_error = Std.Error, df = DF, t = `t-value`, p = `p-value`)
print(model_table)
# Slope of the systems on the AT-rich genes for an AT-rich system (GC percentile 10) and a median one (50)
fe = nlme::fixef(model)
tibble(gc_percentile = c(10, 50), slope = fe[["at_rich"]] + fe[["at_rich:gc_rank"]] * c(0.1, 0.5))

writexl::write_xlsx(list(system_rho = system_rho, model = model_table), paste0(tables_dir, "suppl-text-at-coupling-model.xlsx"))

# Salt in the iModulons compendia: defense systems (percentile among the genes of the same contrast) and sanity check
salt_systems %>% select(reference, contrast, defense_type, statistic, value, percentile, p) %>% arrange(reference, contrast, value) %>% print(n = 40)
salt_top %>% group_by(reference, contrast) %>% summarize(top_genes = paste(na.omit(gene_name), collapse = ","), .groups = "drop")

# Vignette candidates (Picard-T)
candidates = picard_systems %>%
  filter(abs(log2fc) >= min_log2fc, p < max_p, gc_matched_percentile >= 100 - gc_matched_tail | gc_matched_percentile <= gc_matched_tail) %>%
  inner_join(system_sets %>% filter(set_id >= 0, matched_percentile >= min_percentile, abs(corr) >= min_corr) %>% select(genome, defense_system, set_id, corr),
             by = c("genome", "defense_system"), relationship = "many-to-many") %>%
  inner_join(picard_sets %>% select(genome, set_id, phase, condition, set_log2fc = log2fc, set_p = p), by = c("genome", "set_id", "phase", "condition")) %>%
  filter(set_p < max_p, abs(set_log2fc) >= min_set_log2fc, sign(set_log2fc) * sign(corr) == sign(log2fc)) %>%
  left_join(genesets %>% select(genome, set_id, set_name, function_ = `function`), by = c("genome", "set_id")) %>%
  group_by(genome, defense_system, defense_type, condition, phase, log2fc, p, gc_matched_percentile) %>%
  summarize(n_sets = n(), sets = paste0(set_name, " (r = ", round(corr, 2), ", log2 FC = ", round(set_log2fc, 1), ")", collapse = "; "), .groups = "drop") %>%
  arrange(condition, desc(abs(log2fc)))
candidates %>% print(n = 40, width = 250)

# H-NS-mediated response: genome-wide similarity of each condition to the knockouts (median rho across strains)
hns_similarity %>%
  group_by(genes, phase, condition, knockout) %>%
  summarize(n_strains = n(), median_rho = median(rho), share_positive = mean(rho > 0), .groups = "drop") %>%
  select(-share_positive) %>% spread(knockout, median_rho) %>% print(n = 40, width = 250)
# salt vs the other conditions (H-NS knockout, all genes): paired across strains and phases
hns_similarity %>% filter(knockout == "delta-hns", genes == "all genes") %>%
  group_by(condition) %>% summarize(median_rho = median(rho), p_sign = binom.test(sum(rho > 0), n())$p.value, .groups = "drop")

# H-NS markers per condition
hns_markers %>% group_by(marker, phase, condition) %>%
  summarize(n_strains = n(), median_log2fc = median(log2fc), median_percentile = median(percentile), n_p05 = sum(p < max_p), .groups = "drop") %>% print(n = 50)

# Defense systems: response vs AT richness (Spearman across systems), and vs the K-12 H-NS knockout (named genes)
picard_systems %>% group_by(condition, phase) %>%
  summarize(n = n(), rho_gc = cor(log2fc, gc_percentile, method = "spearman"),
            p_gc = cor.test(log2fc, gc_percentile, method = "spearman", exact = FALSE)$p.value, .groups = "drop")
picard_systems %>% filter(n_named_genes > 0) %>% group_by(condition, phase) %>%
  summarize(n = n(), rho_hns = cor(log2fc, hns_log2fc, method = "spearman"), .groups = "drop")
salt_systems %>% filter(statistic == "log2 FC") %>% select(reference, contrast, defense_type, value, percentile, gc_percentile) %>% arrange(reference, contrast, gc_percentile)

# Generate the plots -----

panel_a = per_strain %>%
  ggplot(aes(x = `AT-rich`, y = median_defense)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_vline(xintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_point(aes(color = condition, shape = phase), size = 1) +
  scale_color_manual(values = condition_colors) +
  scale_shape_manual(values = c("Expo" = 1, "ON" = 16)) +
  annotate("point", x = 0, y = 0, shape = 3, size = 1.5) +                                           # the origin is LB 37 °C,
  annotate("text", x = 0, y = 0, label = "LB 37°C", hjust = -0.15, vjust = 1.6, size = 1.8) +        # the reference of every contrast
  xlab("Log2 FC of AT-rich genes\n(GC decile 1)") +
  ylab("Median log2 FC of defense systems") +
  theme_minimal() +
  guides(color = guide_legend(title = "Condition\n(vs LB 37°C)", ncol = 1), shape = guide_legend(title = "Growth phase", ncol = 1)) +
  theme(legend.position = "bottom", legend.title = element_text(size = 6), legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), text = element_text(size = 6))

series_levels = salt_profiles %>% filter(contrast == "MSG, NaCl series") %>% distinct(run_accession, nacl_percent) %>% count(nacl_percent, name = "n_samples")
series_levels   # NaCl levels of the series (1-7%: the "Salinity MSG" project has no 0% NaCl samples)
reference_nacl = min(series_levels$nacl_percent)
panel_b = salt_profiles %>%
  filter(contrast == "MSG, NaCl series") %>%
  mutate(profile = ifelse(is.na(defense_type), "Salt-induced genes", defense_type)) %>%
  group_by(profile) %>% mutate(clr = clr - mean(clr[nacl_percent == reference_nacl])) %>% ungroup() %>%   # relative to the lowest NaCl level (0% when present)
  ggplot(aes(x = nacl_percent, y = clr, color = profile == "Salt-induced genes")) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_point(size = 0.6) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.4) +
  scale_color_manual(values = c("TRUE" = "#CA8258", "FALSE" = "#0F3C5F"), guide = "none") +
  facet_wrap(~profile, nrow = 1) +
  xlab("NaCl (%)") +
  ylab(paste0("CLR relative to ", reference_nacl, "% NaCl")) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), text = element_text(size = 6))

panel_f = panel_b   # S. albidoflavus NaCl series

# GC deciles (as 06-at-rich-silencing/hns-knockouts panel a): Picard-T median across strains per condition and phase; iModulons per contrast
decile_rows = gc_response %>%
  mutate(group = ifelse(dataset == "Picard-T", paste0("Picard-T, ", phase), "iModulons, salt"),
         line = ifelse(dataset == "Picard-T", condition, paste(genome, contrast, sep = ": "))) %>%
  group_by(group, line, gc_decile) %>% summarize(log2fc = median(log2fc), .groups = "drop")
panel_b = decile_rows %>%
  ggplot(aes(x = gc_decile, y = log2fc, group = line, color = line)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_line(linewidth = 0.4) +
  scale_color_manual(values = c(condition_colors, setNames(rep("grey40", n_distinct(decile_rows$line[decile_rows$group == "iModulons, salt"])),
                                                         unique(decile_rows$line[decile_rows$group == "iModulons, salt"]))), breaks = names(condition_colors)) +
  scale_x_continuous(breaks = 1:10) +
  facet_wrap(~group, nrow = 1) +
  xlab("GC content decile (1 = AT-rich)") +
  ylab("Median log2 FC of the genes") +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.minor = element_blank(), text = element_text(size = 6))

knockout_colors = c("delta-hns" = "#0F3C5F", "delta-stpA delta-hns" = "#CA8258", "delta-fis (control)" = "grey60")
panel_c = hns_similarity %>%
  filter(genes == "all genes", knockout %in% names(knockout_colors)) %>%
  mutate(knockout = factor(knockout, levels = names(knockout_colors))) %>%
  ggplot(aes(x = rho, y = condition, color = knockout)) +
  geom_vline(xintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_point(size = 0.6, position = position_jitterdodge(jitter.height = 0, jitter.width = 0.1, dodge.width = 0.6)) +
  scale_color_manual(values = knockout_colors) +
  facet_wrap(~phase, nrow = 1) +
  scale_x_continuous(n.breaks = 3) +
  xlab("Similarity to the knockout (Spearman rho of the genes' log2 FC)") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), legend.position = "bottom", legend.title = element_blank(), legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), text = element_text(size = 6))

marker_levels = c("H-NS signature", "Fis signature (control)", "hns", "stpA", "leuO")
# Boxplots over the strains (one per condition and growth phase), strains as jittered points; drawn with the condition on
# x, then flipped (position_jitterdodge dodges along x)
panel_d = hns_markers %>%
  mutate(marker = factor(marker, levels = marker_levels), condition = fct_rev(factor(condition))) %>%
  ggplot(aes(x = condition, y = log2fc, color = condition, shape = phase, group = interaction(condition, phase))) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_boxplot(fill = NA, outlier.shape = NA, linewidth = 0.25, width = 0.6, position = position_dodge(width = 0.75)) +
  geom_point(size = 0.5, position = position_jitterdodge(jitter.width = 0.15, jitter.height = 0, dodge.width = 0.75, seed = 1)) +
  scale_color_manual(values = condition_colors, guide = "none") +
  scale_shape_manual(values = c("Expo" = 1, "ON" = 16)) +
  facet_wrap(~marker, nrow = 1, drop = FALSE, labeller = label_wrap_gen(15)) +
  scale_y_continuous(n.breaks = 3) +
  coord_flip() +
  ylab("Log2 FC vs LB 37\u00b0C (per strain)") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), legend.position = "bottom", legend.title = element_blank(), legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), text = element_text(size = 6))

panel_e = picard_systems %>%
  filter(condition %in% c("LB + 10g/L NaCl", "M9 +2% glucose")) %>%
  ggplot(aes(x = gc_percentile, y = log2fc)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_point(aes(color = condition, shape = phase), size = 0.6) +
  geom_smooth(aes(group = phase), method = "lm", formula = y ~ x, se = FALSE, color = "black", linewidth = 0.3) +
  scale_color_manual(values = condition_colors, guide = "none") +
  scale_shape_manual(values = c("Expo" = 1, "ON" = 16), guide = "none") +
  facet_wrap(~condition, nrow = 1) +
  xlab("GC content of the defense system (percentile in its genome)") +
  ylab("Log2 FC of the defense system") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), text = element_text(size = 6))

# Figure 3N: the three H-NS markers only, one above the other; the other signatures stay in the exploratory figure
panel_d_markers = panel_d %+% (panel_d$data %>% filter(marker %in% c("hns", "stpA", "leuO"))) +
  facet_wrap(~marker, ncol = 1) +
  ylab("Log2 FC vs LB 37°C\n(per strain)") +
  guides(shape = "none")

(panel_a | panel_b) / (panel_c | panel_d) / (panel_e | panel_f) + plot_layout(heights = c(1, 1, 1))

ggsave(paste0(qc_dir, "salt-vignettes.pdf"), height = 200, width = 180, unit = "mm")

# Save the panels for 00-utilities/figure-panels.R (J and N of Figure 3) -----

saveRDS(list(a = panel_a, b = panel_b, c = panel_c, d = panel_d, d_markers = panel_d_markers, e = panel_e, f = panel_f),
        paste0(panels_dir, "panels-salt.rds"))
