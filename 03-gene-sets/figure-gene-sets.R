# The goal of this script is to look for gene sets whose expression follows defense systems, without a prior marker
# choice, in Picard-T and in the iModulons compendia independently (follow-up of Figure 3j-m; Reviewer 1, 2a). Every
# iModulon of each organism (K-12 iModulons transferred to the Picard-T strains) and every GC content decile is tested
# with the design of Figure 3m: percentile of the system's |r| among the |r| of the gene set with the non-defense genes
# of the same expression decile (50 = like any gene; > 95 expected for 5% of tests). A gene set "recurs" when more
# systems than expected pass the 95th percentile (one-sided binomial test, Benjamini-Hochberg across gene sets).
#   a. median correlation of defense systems with each GC content decile, per dataset
#   b. Picard-T: recurrent gene sets, raw and given the AT-rich genes (AT adjusted)
#   c. the same decile profile as in a, one facet per iModulons species (the grey lines of a, named)
# Checks on the AT-rich association: defense system GC, reproducibility between replicates, curated H-NS targets.

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

genesets_file = paste0(tables_dir, "GENE-SETS.xlsx")   # written by 0-prep-gene-sets.R


min_percentile = 95   # beyond the 95th percentile of the expression-matched background
max_q = 0.05


recurrence = function(df, ...){
  # gene sets passed by more systems than expected (5%), one-sided binomial test, BH across the gene sets of a dataset
  df %>%
    group_by(..., set_name) %>%
    summarize(n_systems = n(), n_beyond = sum(matched_percentile > min_percentile), n_positive = sum(matched_percentile > min_percentile & corr > 0),
              n_genomes = n_distinct(genome[matched_percentile > min_percentile]), median_corr = median(corr), .groups = "drop") %>%
    mutate(share_beyond = n_beyond / n_systems,
           p = map2_dbl(n_beyond, n_systems, ~ binom.test(.x, .y, p = 1 - min_percentile / 100, alternative = "greater")$p.value)) %>%
    group_by(...) %>%
    mutate(q = p.adjust(p, method = "BH")) %>%
    ungroup()
}

# Load input data -----

genesets = read_result_table(genesets_file, "genesets")
system_sets = read_result_table(genesets_file, "system_sets") %>% mutate(across(c(corr, background_percentile, matched_percentile), as_number)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
system_gc = read_result_table(genesets_file, "system_gc") %>% mutate(across(c(gc, gc_percentile), as_number))
at_r2 = read_result_table(genesets_file, "at_condition_r2") %>% mutate(across(starts_with("r2") | starts_with("median"), as_number))
hns = read_result_table(genesets_file, "hns_targets") %>% mutate(mean_corr = as_number(mean_corr)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method
top_genes = read_result_table(genesets_file, "top_genes") %>% mutate(corr = as_number(corr)) %>%
  shown_option()   # 00-utilities: display_samples, vignette_method

system_sets = system_sets %>%
  left_join(genesets %>% select(dataset, genome, set_id, set_name, category), by = c("dataset", "genome", "set_id")) %>%
  left_join(system_gc %>% select(dataset, genome, defense_system, defense_type), by = c("dataset", "genome", "defense_system"))

assertthat::assert_that(!any(is.na(system_sets$set_name)), !any(is.na(system_sets$defense_type)))
assertthat::assert_that(all(system_sets$genome[system_sets$dataset == "iModulons"] %in% names(sp_names)))

# Process the input data -----

# How many system x gene set pairs pass the 95th percentile, against 5% by chance
system_sets %>%
  group_by(dataset, adjustment) %>%
  summarize(n = n(), share_beyond = mean(matched_percentile > min_percentile),
            p = binom.test(sum(matched_percentile > min_percentile), n(), p = 1 - min_percentile / 100, alternative = "greater")$p.value, .groups = "drop")

# Recurrent gene sets: Picard-T across the 15 strains, iModulons per species (BH across gene sets and species)
recurrence_picard = system_sets %>% filter(dataset == "Picard-T") %>% recurrence(dataset, adjustment)
recurrence_imodulons = system_sets %>% filter(dataset == "iModulons") %>% recurrence(dataset, adjustment, genome) %>%
  group_by(dataset, adjustment) %>% mutate(q = p.adjust(p, method = "BH")) %>% ungroup()

recurrence_picard %>% filter(q < max_q) %>% arrange(adjustment, q) %>% print(n = 60, width = 200)
recurrence_imodulons %>% filter(q < max_q) %>% arrange(adjustment, q) %>% mutate(species = sp_names[genome]) %>% print(n = 30, width = 200)

# The DNA damage (LexA) iModulon in Picard-T
recurrence_picard %>% filter(set_name == "DNA Damage")

# AT-rich genes (GC decile 1): correlation with defense systems per dataset (raw)
at_corr = system_sets %>%
  filter(set_name == "GC decile 1", adjustment == "raw")
at_corr %>%
  mutate(species = ifelse(dataset == "Picard-T", "Picard-T (15 E. coli strains)", sp_names[genome])) %>%
  group_by(species) %>%
  summarize(n_systems = n(), median_corr = median(corr), share_positive = mean(corr > 0), n_beyond = sum(matched_percentile > min_percentile),
            p_wilcox = ifelse(n() > 2, wilcox.test(corr, mu = 0)$p.value, NA)) %>%
  arrange(desc(median_corr))

# GC decile profile per iModulons species: positive with the AT-rich genes and decreasing towards the GC-rich ones?
# The slope is fitted on the per-species medians over the ten deciles; n_systems carries the median, so species with
# two or three systems describe those systems rather than the species.
decile_species = system_sets %>%
  filter(dataset == "iModulons", category == "GC content", adjustment == "raw") %>%
  mutate(decile = as.integer(str_remove(set_name, "GC decile ")), species = sp_names[genome])
decile_species_medians = decile_species %>%
  group_by(species, genome, decile) %>%
  summarize(n_systems = n_distinct(defense_system), median_corr = median(corr), .groups = "drop")
decile_species_slopes = decile_species_medians %>%
  group_by(species, genome) %>%
  summarize(n_systems = max(n_systems), at_rich = median_corr[decile == 1], gc_rich = median_corr[decile == 10],
            slope = coef(lm(median_corr ~ decile))[["decile"]],
            decreasing = all(diff(median_corr[order(decile)]) <= 0), .groups = "drop") %>%
  arrange(slope)
decile_species_slopes %>% print(n = 20, width = 200)

# Defense systems are AT-rich: GC percentile of each system in its genome (50 = like any gene)
system_gc %>% group_by(dataset) %>% summarize(n = n(), median_gc_percentile = median(gc_percentile), share_below_25 = mean(gc_percentile < 25), p = wilcox.test(gc_percentile, mu = 50)$p.value)

# Is the AT-rich profile reproducible between replicates of a condition (technical GC bias would not be)?
at_r2 %>% summarize(across(c(r2_gc_decile_1, r2_gc_decile_10, median_r2_genes, median_r2_defense_systems), median))
wilcox.test(at_r2$r2_gc_decile_1, at_r2$median_r2_genes, paired = TRUE)

# Are the AT-rich genes that follow defense systems the curated H-NS targets of K-12?
hns %>% group_by(gene_group) %>% summarize(n_systems = n(), median_genes = median(n_genes), median_corr = median(mean_corr))
hns %>% select(genome, defense_system, gene_group, mean_corr) %>% spread(gene_group, mean_corr) %>% drop_na() %>%
  with(wilcox.test(`AT-rich, H-NS target`, `AT-rich, other`, paired = TRUE))

# Genes most correlated with each defense system (raw)
top_genes %>% filter(adjustment == "raw") %>%
  group_by(dataset, genome, defense_system) %>% slice_max(abs(corr), n = 3) %>% select(dataset, genome, defense_system, gene_name, product, corr) %>% print(n = 50)

# Generate the plots -----

panel_a = system_sets %>%
  filter(category == "GC content", adjustment == "raw") %>%
  mutate(decile = as.integer(str_remove(set_name, "GC decile ")),
         species = case_when(dataset == "Picard-T" ~ "Picard-T (15 strains)", genome == "ecoli" ~ "E. coli (PRECISE-1K)", .default = "other iModulons species")) %>%
  group_by(species, genome, decile) %>%
  summarize(median_corr = median(corr), .groups = "drop") %>%
  group_by(species, decile) %>%
  mutate(median_corr = ifelse(species == "Picard-T (15 strains)", median(median_corr), median_corr)) %>%   # one line for Picard-T
  ungroup() %>%
  distinct(species, genome = ifelse(species == "Picard-T (15 strains)", "picard", genome), decile, median_corr) %>%
  mutate(genome = fct_relevel(genome, "ecoli", "picard", after = Inf)) %>%   # Picard-T and K-12 drawn over the other species
  ggplot(aes(x = decile, y = median_corr, group = genome, color = species, linewidth = species)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_line() +
  # The colours of Figure 3K, read off the figure pdf
  scale_color_manual(values = c("Picard-T (15 strains)" = "#814061", "E. coli (PRECISE-1K)" = "#B94A84", "other iModulons species" = "grey75")) +
  scale_linewidth_manual(values = c("Picard-T (15 strains)" = 0.8, "E. coli (PRECISE-1K)" = 0.6, "other iModulons species" = 0.3)) +
  scale_x_continuous(breaks = 1:10, labels = c("1\nAT-rich", 2:9, "10\nGC-rich")) +   # the decile axis of the H-NS panels below it
  ylab("Median r with\ndefense systems") +
  guides(color = guide_legend(title = NULL, ncol = 1), linewidth = guide_legend(title = NULL, ncol = 1)) +
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_blank(), legend.direction = "vertical",
        axis.title.x = element_blank(), axis.text.x = element_blank(),   # the panel below it carries the decile axis
        panel.grid.minor = element_blank(), text = element_text(size = 6))

shown_sets = recurrence_picard %>% filter(q < max_q) %>% pull(set_name) %>% union("DNA Damage")
panel_b = recurrence_picard %>%
  filter(set_name %in% shown_sets) %>%
  mutate(direction = ifelse(median_corr > 0, "positive", "negative"),
         adjustment = factor(adjustment, levels = adjustment_levels),
         set_name = fct_reorder(set_name, share_beyond * (adjustment == "raw"), .fun = max)) %>%
  ggplot(aes(x = share_beyond * 100, y = set_name)) +
  geom_vline(xintercept = 100 - min_percentile, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_point(aes(color = direction, alpha = q < max_q), size = 1.2) +
  scale_color_manual(values = c("positive" = "#CA8258", "negative" = "#619EBD"), name = "Median correlation") +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.3), guide = "none") +
  facet_wrap(~adjustment, nrow = 1) +
  expand_limits(x = 0) +
  xlab("Defense systems beyond the 95th percentile (%)") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), legend.position = "bottom",
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), text = element_text(size = 6))

(panel_a | panel_b) + plot_layout(widths = c(1, 2.2))

ggsave(paste0(qc_dir, "defense-genesets.pdf"), height = 90, width = 180, unit = "mm")

# The grey lines of panel a, one facet per species: each defense system in grey, the median of the species over them.
# Facets are ordered by the slope of the median, so the species that follow the AT-rich genes and lose that correlation
# towards the GC-rich ones come first.
species_labels = decile_species_slopes %>%
  transmute(species, label = sprintf("%s (%d)", species, n_systems))
labelled_systems = decile_species %>%
  left_join(species_labels, by = "species") %>% mutate(label = factor(label, levels = species_labels$label))
labelled_medians = decile_species_medians %>%
  left_join(species_labels, by = "species") %>% mutate(label = factor(label, levels = species_labels$label))

panel_c = ggplot(labelled_systems, aes(x = decile, y = corr)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_line(aes(group = defense_system), color = "grey80", linewidth = 0.2) +
  geom_line(data = labelled_medians, aes(y = median_corr), color = "#0F3C5F", linewidth = 0.6) +
  facet_wrap(~label, ncol = 4) +
  scale_x_continuous(breaks = 1:10) +   # the facets are too narrow for the AT-rich/GC-rich labels of panel a
  xlab("GC content decile of the non-defense genes (1 = AT-rich, 10 = GC-rich)") +
  ylab("Correlation with defense systems") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), text = element_text(size = 6), strip.text = element_text(size = 6, face = "italic"))

panel_c

ggsave(paste0(qc_dir, "gc-deciles-per-species.pdf"), height = 90, width = 180, unit = "mm")

# Save the panel for 00-utilities/figure-panels.R (K of Figure 3) -----

saveRDS(list(a = panel_a), paste0(panels_dir, "panels-gene-sets.rds"))

# Write the tables -----

bind_rows(recurrence_picard %>% mutate(genome = "15 strains"), recurrence_imodulons) %>%
  mutate(species = ifelse(dataset == "Picard-T", "Escherichia coli (Picard-T)", sp_names[genome])) %>%
  select(dataset, species, adjustment, set_name, n_systems, n_beyond, n_positive, n_genomes, share_beyond, median_corr, p, q) %>%
  arrange(dataset, species, adjustment, q) %>%
  write_tsv(paste0(tables_dir, "main-03k-geneset-recurrence.tsv"))
