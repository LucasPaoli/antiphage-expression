# The goal of this script is to test and plot the co-expression of the two CRISPR-Cas transcription units (cas3 on its
# own, and the Cascade + adaptation TU) with the three H-NS layer markers (hns, stpA and the antagonist leuO), in the two
# strains of the interference experiment (ECOR-46 and BW25113). The TUs come from the OpDetect map
# (02-transcriptional-units), so each unit is the median CLR of the cas genes it holds, as a defense system is elsewhere.
#
# Correlations are computed across the conditions of each strain (replicate runs averaged) and across runs, with each
# correlation method and each adjustment (00-utilities: correlation_methods, adjustment_levels); the figure and the
# printed table show one option (locus_method, as Figures 2i and 4b: one locus over ~13 conditions, where one extreme
# condition can drive a Pearson r). The AT-adjusted test is a partial correlation given the AT-rich profile, so it is
# tested with one degree of freedom less.
#
# Output (crispr-tu-markers/): CRISPR-TU-MARKER-CORRELATIONS.xlsx (sheets correlations, tus, markers) and
# figure-crispr-tu-markers.pdf

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

strains = c("ECOR-46", "BW25113")      # the two strains of the interference experiment
marker_names = c("hns", "stpA", "leuO")   # leuO: H-NS antagonist, an alternative route to de-repression
system_pattern = regex("^CAS", ignore_case = TRUE)   # defense systems of the locus (sys_id of the TU tables)

defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")   # 04-defense-tu-tables.R
output_dir = paste0(qc_dir, "crispr-tu-markers/")   # exploratory: not a figure of the paper
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Load input data -----

expression = map(set_names(sample_kinds), picardt_expression)   # 00-utilities: QC-passed conditions and runs
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T")
defense = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c")   # curated defense genes (all strains)
tu_genes = readxl::read_excel(defense_tus_file, sheet = "genes") %>%
  left_join(defense) %>%
  filter(!is.na(defense_type), str_detect(defense_type, system_pattern)) %>%
  left_join(gene_gc)

strain_gc = gene_gc %>%
  filter(dataset == "Picard-T") %>%
  rename(reference = genome) %>%
  filter(reference %in% unique(tu_genes$reference)) %>%
  group_by(reference) %>%
  summarize(gc = median(gc, na.rm = TRUE))

tu_genes %>%
  group_by(reference, tu_id, tu_n_genes) %>%
  summarize(gc = median(gc), .groups = "drop") %>%
  ggplot() +
  geom_col(aes(x = gc, y = tu_id)) +
  geom_vline(aes(xintercept = gc), data = strain_gc, linetype = "dashed") +
  facet_grid(reference ~ ., scales = "free_y", space = "free_y")

tu_genes %>%
  group_by(reference, tu_id, tu_n_genes) %>%
  summarize(gc = median(gc), .groups = "drop") %>%
  left_join(strain_gc %>% rename(strain_gc = gc), by = "reference") %>%
  ggplot(aes(y = tu_id)) +
  geom_vline(aes(xintercept = gc), data = strain_gc, linetype = "dashed") +
  geom_segment(aes(x = strain_gc, xend = gc, yend = tu_id)) +
  geom_point(aes(x = gc)) +
  facet_grid(reference ~ ., scales = "free_y", space = "free_y")

# The two CRISPR TUs of each strain, labelled by the cas genes they hold (in transcription order) -----

tus = tu_genes %>%
  arrange(reference, tu_id, tu_position) %>%
  group_by(reference, tu_id) %>%
  summarize(sys_id = paste(sort(unique(sys_id)), collapse = ", "), n_genes = n(),
            genes = list(Geneid), tu_label = paste(coalesce(gene_name, Geneid), collapse = "-"), .groups = "drop") %>%
  arrange(reference, desc(n_genes)) %>%
  # short label for the figure strips: the first and last gene of the unit, with the number of genes
  mutate(tu_short = map2_chr(tu_label, n_genes, ~ if (.y == 1) .x else
    sprintf("%s..%s (%d genes)", str_split_i(.x, "-", 1), str_split_i(.x, "-", -1), .y)))
assertthat::assert_that(nrow(tus) > 0, msg = "Well, no CRISPR TU found: check system_pattern against the sys_id column")
tus %>% select(-genes) %>% print(width = 200)

# Marker genes of each strain (names unique in the strain, non-defense) -----

markers = gene_gc %>%
  filter(genome %in% strains, gene_name %in% marker_names, !Geneid %in% defense$Geneid) %>%
  group_by(genome, gene_name) %>% filter(n() == 1) %>% ungroup() %>%
  select(reference = genome, marker = gene_name, Geneid)
missing = expand_grid(reference = strains, marker = marker_names) %>% anti_join(markers, by = c("reference", "marker"))
if (nrow(missing) > 0) { message("Markers not found (or not unique) in the strain:"); print(missing) }

# Correlations -----

correlations = map_dfr(set_names(correlation_methods), function(method){
  map_dfr(strains, function(strain){
    strain_defense = defense %>% filter(reference == strain)
    strain_tus = tus %>% filter(reference == strain)
    strain_markers = markers %>% filter(reference == strain)
    map_dfr(set_names(sample_kinds), function(kind){
      mat = clr_matrix(expression[[kind]] %>% filter(reference == strain) %>% select(sample, Geneid, clr))
      at = profiles(mat, list(at_rich_genes(gene_gc %>% filter(genome == strain), colnames(mat), strain_defense$Geneid)))[, 1]
      map_dfr(set_names(adjustment_levels), function(adjustment){
        adjusted = adjust_matrix(mat, adjustment, at)
        tu_prof = profiles(adjusted, set_names(map(strain_tus$genes, ~ intersect(.x, colnames(adjusted))), strain_tus$tu_id))
        marker_prof = profiles(adjusted, set_names(as.list(strain_markers$Geneid), strain_markers$marker))
        expand_grid(tu_id = strain_tus$tu_id, marker = strain_markers$marker) %>%
          mutate(pmap_dfr(list(tu_id, marker), function(tu, m)
            partial_corr_test(marker_prof[, m], tu_prof[, tu], method,   # 00-utilities, as the co-expression table
                              n_covariates = if (adjustment == "raw") 0 else 1)))
      }, .id = "adjustment")
    }, .id = "samples")
  }, .id = "strain_index") %>% mutate(reference = strains[as.integer(strain_index)]) %>% select(-strain_index)
}, .id = "method") %>%
  left_join(tus %>% select(reference, tu_id, tu_label, tu_short, n_genes), by = c("reference", "tu_id")) %>%
  mutate(marker = factor(marker, levels = marker_names),
         reference = factor(reference, levels = strains),
         adjustment = factor(adjustment, levels = adjustment_levels),
         q = p.adjust(p, method = "BH"), .by = c(method, samples, adjustment)) %>%
  arrange(method, samples, adjustment, reference, desc(n_genes), marker) %>%
  select(reference, tu_id, tu_label, tu_short, n_genes, marker, method, samples, adjustment, n_samples, corr, p, q)

# Shown option (00-utilities: display_samples and locus_method) -----

shown = shown_option(correlations, method = locus_method)
symbol = c("pearson" = "r", "spearman" = "rho")[[locus_method]]
message(sprintf("\n%s across %s, defense TUs of the CRISPR-Cas locus vs the H-NS markers:", symbol, display_samples))
shown %>% select(reference, tu_short, marker, adjustment, n_samples, corr, p, q) %>%
  mutate(across(c(corr, p, q), ~ signif(.x, 2))) %>% print(n = 50, width = 200)

# Figure: one point per condition, the TU against the marker -----

points = map_dfr(strains, function(strain){
  strain_tus = tus %>% filter(reference == strain)
  strain_markers = markers %>% filter(reference == strain)
  cond = expression$conditions %>% filter(reference == strain)
  cond_mat = clr_matrix(cond %>% select(sample, Geneid, clr))
  run_mat = clr_matrix(expression$runs %>% filter(reference == strain) %>% select(sample, Geneid, clr))
  run_condition = expression$runs %>% filter(reference == strain) %>% distinct(sample, condition) %>% deframe()
  phase_of = cond %>% distinct(sample, phase) %>% deframe()
  expand_grid(tu_id = strain_tus$tu_id, marker = strain_markers$marker) %>%
    mutate(data = pmap(list(tu_id, marker), function(tu, m){
      y = example_profile(cond_mat, run_mat, run_condition, strain_tus$genes[[match(tu, strain_tus$tu_id)]])
      x = example_profile(cond_mat, run_mat, run_condition, strain_markers$Geneid[strain_markers$marker == m])
      inner_join(x %>% select(condition, x = value, x_sd = sd), y %>% select(condition, y = value, y_sd = sd), by = "condition")
    })) %>%
    unnest(data) %>%
    mutate(reference = strain, phase = unname(phase_of[condition]))
}) %>%
  left_join(tus %>% select(reference, tu_id, tu_short, n_genes), by = c("reference", "tu_id")) %>%
  mutate(marker = factor(marker, levels = marker_names),
         row = fct_inorder(paste0(reference, "\n", tu_short)))

p_label = function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
labels = shown %>%
  arrange(adjustment) %>%
  mutate(row = factor(paste0(reference, "\n", tu_short), levels = levels(points$row)),
         label = sprintf("%s = %.2f, %s (%s)", symbol, corr, p_label(p), adjustment_short[as.character(adjustment)])) %>%
  summarize(label = paste(label, collapse = "\n"), .by = c(row, marker))

figure = points %>%
  ggplot(aes(x = x, y = y)) +
  geom_segment(aes(x = x - x_sd, xend = x + x_sd, yend = y), linewidth = 0.25, colour = "grey60", na.rm = TRUE) +
  geom_segment(aes(y = y - y_sd, yend = y + y_sd, xend = x), linewidth = 0.25, colour = "grey60", na.rm = TRUE) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.3) +
  geom_point(aes(colour = phase), size = 1) +
  geom_text(data = labels, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.2, size = 1.7, lineheight = 1.2) +
  scale_colour_manual(values = phase_colors, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  facet_grid(row ~ marker, scales = "free") +
  labs(x = "marker gene (CLR)", y = "CRISPR-Cas transcription unit (median CLR)") +
  theme_minimal() +
  theme(text = element_text(size = 6), strip.text.y = element_text(size = 5), panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.key.size = unit(2, "mm"))

figure
