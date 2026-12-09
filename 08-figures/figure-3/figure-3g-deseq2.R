# The goal of this script is to reproduce Figure 3g (share of differentially expressed defense systems per condition,
# compared to the share of differentially expressed genes) and to add its statistics:
#   - per bar (comparison x medium x direction): binomial test of the number of DE defense systems against the
#     genome-wide share of DE genes of the same comparison (the dashed line), BH-adjusted across bars (stars)
#   - robustness: Cochran-Mantel-Haenszel test of the same comparison stratified by strain (strains differ in their
#     number of systems and in their share of DE genes), printed and written to the results table
#
# DE calls are those of the paper (data-process-DESeq2.R: DESeq2 per strain, design ~ condition, runs as replicates):
# padj <= 0.05 and |log2 FC| >= 1. A defense system is DE from the median log2 FC of its genes and the Fisher
# combination of their adjusted p-values (as in figure-3bg-deseq2.R of the paper; the pooling is not the same unit as
# single genes, see PARAMETERS.md). Defense genes: curated Google Sheet, as in all revision analyses.
#
# Output: 08-figures/main-03g-deseq2.xlsx (systems, genes, tests) and 08-figures/figure-3g-deseq2.pdf

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

# deseq2_table: 00-utilities (data-process-DESeq2.R of the paper)
figure3g_file = paste0(tables_dir, "main-03g-deseq2.xlsx")             # output: one sheet per table

# deseq2_reference_medium, deseq2_medium_labels, deseq2_comparison_levels, deseq2_orient(): 00-utilities (shared with the
# native TF expression of 07-local-regulation); DE calls (de_padj_threshold, de_log2fc_threshold, de_status, de_systems):
# 00-utilities (shared with the SOS experiment, 05-marker-vignettes/sos)

# Load input data -----

deseq2 = read_tsv(deseq2_table, show_col_types = FALSE)
defense = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, defense_system, Geneid)

# Sanity checks
assertthat::assert_that(all(c("Geneid", "reference", "condition_1", "condition_2", "log2FoldChange", "padj") %in% names(deseq2)))
assertthat::assert_that(mean(defense$Geneid %in% deseq2$Geneid) > 0.9, msg = "Well, most defense genes are not in the DESeq2 table")
assertthat::assert_that(all(unique(c(str_remove(deseq2$condition_1, "_at_.*"), str_remove(deseq2$condition_2, "_at_.*"))) %in% names(deseq2_medium_labels)))

# Process the input data -----

genes = deseq2_orient(deseq2) %>%
  mutate(status = de_status(log2fc, padj)) %>%
  select(reference, Geneid, comparison, medium, log2fc, padj, status)

systems = de_systems(genes, defense, comparison, medium)   # 00-utilities

# Share of DE (up, down) per comparison and medium: defense systems and all genes (the dashed line)
share = function(x) x %>%
  group_by(comparison, medium) %>%
  summarize(n = n(), up = sum(status == "up"), down = sum(status == "down"), .groups = "drop") %>%
  pivot_longer(c(up, down), names_to = "direction", values_to = "n_sig") %>%
  mutate(share = n_sig / n)

systems_share = share(systems)
genes_share = share(genes)

# Statistics -----

# Binomial test per bar: DE defense systems vs the genome-wide share of DE genes (dashed line)
tests = systems_share %>%
  inner_join(genes_share %>% select(comparison, medium, direction, genes_share = share), by = c("comparison", "medium", "direction")) %>%
  mutate(p_binomial = pmap_dbl(list(n_sig, n, genes_share), function(k, n, p0) binom.test(k, n, p = p0)$p.value),
         padj_binomial = p.adjust(p_binomial, method = "BH"),
         stars = significance_stars(padj_binomial, none = ""))   # 00-utilities

# Cochran-Mantel-Haenszel per bar, stratified by strain: 2 x 2 x strains (defense system vs gene, DE vs not)
units = bind_rows(systems %>% mutate(unit = "defense system"), genes %>% mutate(unit = "gene")) %>% select(unit, reference, comparison, medium, status)
cmh = function(comp, med, dir){
  counts = units %>%
    filter(comparison == comp, medium == med) %>%
    mutate(de = factor(status == dir, levels = c(TRUE, FALSE)), unit = factor(unit, levels = c("defense system", "gene"))) %>%
    group_by(reference) %>% filter(any(unit == "defense system"), n_distinct(de) == 2) %>% ungroup()   # informative strata only
  if (n_distinct(counts$reference) < 2) return(tibble(cmh_odds_ratio = NA_real_, p_cmh = NA_real_))
  test = mantelhaen.test(table(counts$unit, counts$de, counts$reference))
  tibble(cmh_odds_ratio = unname(test$estimate), p_cmh = test$p.value)
}
tests = tests %>%
  bind_cols(pmap_dfr(list(tests$comparison, tests$medium, tests$direction), cmh)) %>%
  mutate(padj_cmh = p.adjust(p_cmh, method = "BH"))

tests %>%
  mutate(across(c(share, genes_share), ~ round(100 * .x, 1)), across(c(p_binomial, padj_binomial, p_cmh, padj_cmh, cmh_odds_ratio), ~ signif(.x, 2))) %>%
  arrange(factor(comparison, levels = deseq2_comparison_levels), factor(medium, levels = names(deseq2_medium_labels)), direction) %>%
  print(n = 40, width = 250)

# Generate the plots -----

plot_data = function(x) x %>%
  mutate(sign = ifelse(direction == "up", 1, -1),
         comparison = factor(comparison, levels = deseq2_comparison_levels),
         medium = factor(deseq2_medium_labels[medium], levels = rev(deseq2_medium_labels)))

x_limit = max(45, ceiling(100 * max(tests$share, tests$genes_share)) + 8)   # room for the stars
panel_g = plot_data(tests) %>%
  ggplot() +
  geom_col(aes(x = sign * 100 * share, y = medium, fill = direction), alpha = 0.9) +
  geom_vline(xintercept = 0, color = "white") +
  geom_segment(aes(x = sign * 100 * genes_share, xend = sign * 100 * genes_share, y = as.numeric(medium) - 0.45, yend = as.numeric(medium) + 0.45),
               linewidth = 0.5, linetype = "dashed") +
  geom_text(aes(x = sign * (100 * pmax(share, genes_share) + 4), y = medium, label = stars), size = 2, vjust = 0.75) +
  scale_x_continuous(limits = c(-x_limit, x_limit), breaks = seq(-40, 40, 20), labels = abs) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_manual(values = c("up" = "#CA8258", "down" = "#619EBD")) +
  facet_grid(~ comparison) +
  xlab("Percentage of differentially expressed defense systems") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        text = element_text(size = 6),
        axis.title.y = element_blank(),
        legend.position = "none")

panel_g

# Suppl. Figure 4: the same shares, strain by strain -----

# One row per strain, medium and comparison: the share of its defense systems that are DE, against the share of all
# its genes (the dashed segment), as panel G does for the collection
share_per_strain = function(x) x %>%
  group_by(reference, comparison, medium) %>%
  summarize(n = n(), up = sum(status == "up"), down = sum(status == "down"), .groups = "drop") %>%
  pivot_longer(c(up, down), names_to = "direction", values_to = "n_sig") %>%
  mutate(share = n_sig / n)

per_strain = share_per_strain(systems) %>%
  inner_join(share_per_strain(genes) %>% select(reference, comparison, medium, direction, genes_share = share),
             by = c("reference", "comparison", "medium", "direction"))
per_strain %>% count(comparison, medium) %>% print(n = 20)

# The same test as panel G, one bar at a time: the DE defense systems of that strain against the share of its own
# genes that are DE (the dashed segment), binomial, BH-adjusted over every bar of the panel. Panel G pools the
# strains and adds a Cochran-Mantel-Haenszel test stratified by strain; here each strain is its own bar, so the
# binomial test is the whole of it. A strain with no DE gene at all gives a share of zero to test against, which
# binom.test refuses, so those bars carry no star rather than stopping the panel.
per_strain = per_strain %>%
  mutate(p_binomial = pmap_dbl(list(n_sig, n, genes_share),
                               function(k, n, p0) if (p0 <= 0 || p0 >= 1) NA_real_ else binom.test(k, n, p = p0)$p.value),
         padj_binomial = p.adjust(p_binomial, method = "BH"),
         stars = ifelse(is.na(padj_binomial), "", significance_stars(padj_binomial, none = "")))   # 00-utilities
message(sum(per_strain$stars != ""), " of ", nrow(per_strain), " bars of Suppl. Figure 4 are significant; ",
        sum(is.na(per_strain$p_binomial)), " could not be tested (no differentially expressed gene in the strain)")

panel_per_strain = per_strain %>%
  mutate(sign = ifelse(direction == "up", 1, -1),
         comparison = factor(comparison, levels = deseq2_comparison_levels),
         medium = factor(deseq2_medium_labels[medium], levels = deseq2_medium_labels),   # the labels of panel G, not the
         strain = factor(reference, levels = rev(sort(unique(reference))))) %>%           # raw DESeq2 condition names
  ggplot() +
  geom_col(aes(x = sign * 100 * share, y = strain, fill = direction), alpha = 0.9) +
  geom_vline(xintercept = 0, color = "white") +
  geom_segment(aes(x = sign * 100 * genes_share, xend = sign * 100 * genes_share,
                   y = as.numeric(strain) - 0.45, yend = as.numeric(strain) + 0.45), linewidth = 0.3, linetype = "dashed") +
  geom_text(aes(x = sign * (100 * pmax(share, genes_share) + 5), y = strain, label = stars), size = 2, vjust = 0.75) +
  scale_x_continuous(limits = c(-112, 112), breaks = seq(-100, 100, 50), labels = abs) +   # room for the stars
  scale_y_discrete(drop = FALSE) +
  scale_fill_manual(values = c("up" = "#CA8258", "down" = "#619EBD")) +
  facet_grid(medium ~ comparison, switch = "y") +   # the media read down the left, as the figure
  xlab("Percentage of differentially expressed defense systems") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        strip.text.y.left = element_text(angle = 90), strip.placement = "outside", text = element_text(size = 6),
        axis.title.y = element_blank(), legend.position = "none")
panel_per_strain

# Save the panels for 00-utilities/figure-panels.R (G of Figure 3, and Suppl. Figure 4) -----

saveRDS(list(g = panel_g, per_strain = panel_per_strain), paste0(panels_dir, "panels-figure-3g.rds"))

# Write the tables -----

tables = list(systems = systems, genes_share = genes_share, tests = tests)
map_int(tables, nrow)
dir.create(dirname(figure3g_file), showWarnings = FALSE, recursive = TRUE)
writexl::write_xlsx(tables, figure3g_file)   # one sheet per table

# Suppl. Figure 4, the same responses strain by strain
write_tsv(per_strain, paste0(tables_dir, "suppl-04-deseq2-per-strain.tsv"))
