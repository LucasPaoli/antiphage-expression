# The goal of this script is to redo the iModulons analyses of the paper on the uncentred expression data
# (11 compendia, 02-data-process-imodulons-uncentred.R and 0-prep-imodulons.R), with the designs and
# statistics of the original panels (the quorum-sensing analysis, Reviewer 1 2b, is in 05-marker-vignettes/qs/):
#   - Figure 2e   : expression rank of defense genes per species (all defense gene x sample ranks, as the paper)
#   - Figure 2g   : dynamic range (max - min CLR across conditions, replicates averaged) of defense genes vs the
#                   other genes of their species, one row per species (share above the species' median, binomial test)
#   - Suppl.      : median CLR vs expression rank, defense and ribosomal protein genes highlighted
#   - Suppl.      : expression rank of every defense system (one box per system), by species and by defense type
#   - Suppl.      : correlations between defense genes (same system / different systems / random genes)
#   (the Figure 4 supplement, global vs local regulation: figure-imodulons-global-local.R)
#   - Reviewer 3 1 : numbers of species, strains, defense systems and subtypes analysed

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

imodulons_dir = tables_dir   # 00-utilities: where 0-prep-imodulons.R writes its tables
correlations_file = paste0(imodulons_dir, "main-02de-imodulons-correlations.xlsx")   # written by 0-prep-imodulons.R



# defense_category(), defense_category_colors, dynamic_range_rows(), plot_dynamic_range_rows(): 00-utilities (shared with Figure 2d)

# Load input data -----

gene_summary = read_tsv(file.path(imodulons_dir, "IMODULONS-GENE-SUMMARY.tsv.gz"))
defense_ranks = read_tsv(file.path(imodulons_dir, "IMODULONS-DEFENSE-RANKS.tsv.gz"))
expression = read_tsv(imodulons_transcripto_table)
# The curated defenses of the compendia (Supplementary Table 1), which holds the genes that have expression data: the
# numbers below are therefore the numbers analysed, with no filter left to apply here
imodulons_defenses_metadata = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
  filter(reference %in% names(sp_names))
imodulons_gff_summary = read_tsv(file.path(data_dir, "IMODULONS-SUMMARY-GFFs.tsv.gz")) %>% filter(reference %in% names(sp_names))

gene_pairs = read_result_table(correlations_file, "gene_pairs") %>% shown_option()   # 00-utilities: display_imodulons_samples, display_centring, Pearson
picard_defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses")

assertthat::assert_that(all(names(sp_names) %in% gene_summary$reference), all(gene_summary$reference %in% names(sp_names)))

# Numbers analysed (Reviewer 3, 1) -----

dataset_numbers = rbind(
  picard_defenses %>%
    summarize(dataset = "Picard-T", genomes = length(unique(reference)), defense_systems = length(unique(defense_system)),
              defense_types = length(unique(defense_type)), defense_subtypes = length(unique(defense_subtype)), defense_genes = n()),
  imodulons_defenses_metadata %>%
    summarize(dataset = "iModulons", genomes = length(unique(reference)), defense_systems = length(unique(defense_system)),
              defense_types = length(unique(defense_type)), defense_subtypes = length(unique(defense_subtype)), defense_genes = n())
)
dataset_numbers
bind_rows(picard_defenses %>% select(defense_type, defense_subtype), imodulons_defenses_metadata %>% select(defense_type, defense_subtype)) %>%
  summarize(defense_types = length(unique(defense_type)), defense_subtypes = length(unique(defense_subtype)))   # both datasets together
# samples per compendium; in S. enterica (core compendium, uncentred matrices per strain) some genes are missing from
# the samples of some strains, so the number of samples varies between genes
gene_summary %>%
  group_by(reference) %>%
  summarize(genes = n(), samples = max(n_samples), genes_in_all_samples = sum(n_samples == max(n_samples))) %>%
  mutate(species = sp_names[reference])

# Figure 2e: expression rank of defense genes -----

# All defense gene x sample ranks, as in the paper: one box per species, so pooling the samples shows the full range of
# ranks across conditions (the per-gene dynamic range is panel g). Labels: number of defense systems.
defense_genes_rank = defense_ranks %>% mutate(species = sp_names[reference])
defense_genes_rank %>% group_by(species) %>% summarize(n_genes = n_distinct(Geneid), n_samples = n_distinct(run_accession), median_rank_percent = median(rank_percent)) %>% arrange(median_rank_percent)
defense_genes_rank %>% summarize(median_rank_percent = median(rank_percent), in_bottom_half = mean(rank_percent > 50))

# Species ordered by the median rank of their defense genes, the most expressed at the bottom (also the row order of
# panel g, which shares these labels in the composite); labels with the number of defense systems
species_order = defense_genes_rank %>%
  group_by(reference, species) %>%
  summarize(n_systems = n_distinct(defense_system), n_genes = n_distinct(Geneid), n_samples = n_distinct(run_accession),
            median_rank_percent = median(rank_percent), .groups = "drop") %>%
  arrange(median_rank_percent) %>%   # first level = bottom row = the most expressed (top % ascending)
  mutate(label = paste0(species, " (", n_systems, ifelse(n_systems == 1, " system)", " systems)")))
species_order

panel_e = defense_genes_rank %>%
  mutate(label = factor(deframe(species_order %>% select(reference, label))[reference], levels = species_order$label)) %>%
  ggplot(aes(x = rank_percent, y = label)) +
  geom_boxplot(color = "#0F3C5F", fill = "#0F3C5F", alpha = .2, outlier.shape = NA, linewidth = 0.3) +
  xlab("Ranked expression (top %)") +
  scale_x_reverse(limits = c(100, 0), breaks = c(100, 75, 50, 25, 0), expand = c(0, 0)) +
  ggtitle(paste0("iModulons (", n_distinct(defense_genes_rank$species), " species)")) +
  theme_figure() +
  theme(axis.text.y = element_text(face = "italic"), plot.title = element_text(size = 6, hjust = 0))
panel_e


expression %>%
  ggplot() +
  geom_density(aes(x = log2(tpm))) +
  facet_wrap(~reference, nrow = 4) +
  theme_figure()

# Figure 2g: dynamic range of defense genes vs all genes -----

# Max - min CLR across conditions (replicate samples averaged, 0-prep-imodulons.R), one row per species (order of panel
# e): the other genes of the species as a grey bar (median, interquartile range), defense genes as points; share of
# defense genes above their species' median (50% for genes like the others), binomial test (00-utilities). Each species
# is compared with its own genes: the dynamic range grows with the number of conditions, which differs between species.
dynamic_range = dynamic_range_rows(gene_summary %>% transmute(stratum = reference, defense = !is.na(defense_system),
                                                              category = defense_category(defense_type), log2fc = log2fc_condition))
dynamic_range$test
dynamic_range$per_stratum %>% left_join(dynamic_range$background, by = "stratum") %>% mutate(species = sp_names[stratum]) %>% print(n = 20)

panel_g = plot_dynamic_range_rows(dynamic_range, row_labels = rev(deframe(species_order %>% select(reference, label)))) +   # rows of panel e (top to bottom)
  ggtitle(paste0("iModulons (", nrow(species_order), " species)")) +
  theme(axis.text.y = element_text(face = "italic"), plot.title = element_text(size = 6, hjust = 0))
panel_g

# The panels as Figure 2 shows them -----

# D and E sit under the Picard-T panels of the same kind (A, B and C, 08-figures/figure-2/figure-2adf-picardt-expression.R)
# and carry the axes they share: D the ranked expression, E the rows of C, which names the species for both
panel_e = panel_e + xlab("Ranked expression (top %)") + theme(legend.position = "bottom")
panel_g = panel_g + theme(axis.text.y = element_blank(), legend.position = "bottom")

saveRDS(list(e = panel_e, g = panel_g), paste0(panels_dir, "panels-imodulons.rds"))   # D and E of Figure 2: panels_dir,
                                                                                     # as 00-utilities/figure-panels.R reads it

# Dynamic range expected at the expression level of defense genes: all genes in the same expression-rank bins (deciles, per species)
gene_summary_binned = gene_summary %>% group_by(reference) %>% mutate(rank_bin = ntile(median_rank_percent, 10)) %>% ungroup()
gene_summary_binned %>%
  group_by(reference, rank_bin) %>%
  summarize(all_median = median(log2fc_condition[is.na(defense_system)]), defense_median = median(log2fc_condition[!is.na(defense_system)]), n_defense = sum(!is.na(defense_system)), .groups = "drop") %>%
  filter(n_defense > 0) %>%
  summarize(bins = n(), defense_above = sum(defense_median > all_median), median_difference = median(defense_median - all_median))

# Suppl.: median CLR vs expression rank -----

ribosomal_genes = imodulons_gff_summary %>% filter(grepl("^rp[lsm][A-Z]", gene_name) | (grepl("ribosomal (subunit )?protein [LS][0-9]", gene_product, ignore.case = TRUE) & !grepl("transferase|ligase|modif|maturation", gene_product, ignore.case = TRUE))) %>% pull(im_gene_id)

rank_var = gene_summary %>%
  arrange(median_clr) %>%
  group_by(reference) %>%
  mutate(scaled_rank = 1:n()/n()) %>%
  ungroup() %>%
  mutate(type = case_when(!is.na(defense_system) ~ "Defense proteins", Geneid %in% ribosomal_genes ~ "Ribosomal proteins", .default = NA),
         sp = sp_names[reference])

rank_var %>% filter(!is.na(type)) %>% group_by(type) %>% summarize(median_scaled_rank = median(scaled_rank), median_clr = median(median_clr), median_sd = median(sd_clr))

rank_var %>%
  ggplot() +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr), linewidth = 0.1, alpha = .5, color = "lightgrey") +
  geom_point(aes(x = scaled_rank, y = median_clr), size = 0.3, color = "grey") +
  geom_segment(aes(x = scaled_rank, xend = scaled_rank, y = median_clr - sd_clr, yend = median_clr + sd_clr, color = type), linewidth = 0.1, data = . %>% filter(!is.na(type))) +
  geom_point(aes(x = scaled_rank, y = median_clr, color = type), size = 0.3, data = . %>% filter(!is.na(type))) +
  ylab("Median CLR") +
  xlab("Genes ranked by expression (top %)") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(100, 75, 50, 25, 0)) +
  scale_y_continuous(breaks = seq(-10, 14, 2)) +
  scale_color_manual(values = c("Defense proteins" = "#CA8258", "Ribosomal proteins" = "#619EBD")) +
  coord_cartesian(clip = "off", expand = F) +
  facet_wrap(~sp, nrow = 4, scales = "free_y") +
  theme_minimal() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        axis.text = element_text(size = 6),
        axis.title = element_text(size = 6),
        strip.text = element_text(size = 6, face = "italic"),
        panel.grid.minor = element_blank())

ggsave(paste0(qc_dir, "gene-rank-var-allsp.jpg"), height = 200, width = 180, unit = "mm")

# Suppl.: expression rank of every defense system -----

# One box per defense system: its median gene rank in each sample (panel e pools the genes of a species; here each
# system is kept apart), by species and by defense type, as the two supplementary panels of the preprint
system_ranks = defense_ranks %>%
  group_by(reference, defense_system, defense_type, run_accession) %>%
  summarize(rank_percent = median(rank_percent), .groups = "drop") %>%
  mutate(species = sp_names[reference], system = paste0(system_label(defense_system), " (", species, ")"))
system_ranks %>% group_by(defense_system) %>% summarize(median_rank = median(rank_percent)) %>%
  summarize(systems = n(), median_rank = median(median_rank), in_top_quarter = mean(median_rank <= 25))

plot_system_ranks = function(x, facet, label_size = 4)
  x %>%
    ggplot(aes(x = rank_percent, y = reorder(system, rank_percent, FUN = median))) +
    geom_boxplot(fill = NA, colour = "#0F3C5F", width = 0.6, linewidth = 0.2, outlier.shape = NA) +
    geom_vline(xintercept = 50, linetype = "dashed", linewidth = 0.2, colour = "grey60") +
    geom_vline(xintercept = c(25, 75), linetype = "dotted", linewidth = 0.2, colour = "grey80") +
    scale_x_continuous(limits = c(1, 100)) +
    facet_grid(rows = vars(.data[[facet]]), scales = "free_y", space = "free_y", switch = "y") +
    xlab("Ranked expression (top %)") +
    theme_minimal() +
    theme(axis.title.y = element_blank(), axis.title.x = element_text(size = 6), axis.text = element_text(size = 6),
          strip.text.y.left = element_text(size = label_size, angle = 0, hjust = 1), strip.placement = "outside",
          panel.grid = element_blank(), panel.spacing = unit(0.5, "mm"))

plot_system_ranks(system_ranks %>% mutate(species = factor(species, levels = sort(sp_names))), "species", label_size = 5)
ggsave(paste0(qc_dir, "defense-expression-species.pdf"), height = 220, width = 120, unit = "mm")

plot_system_ranks(system_ranks, "defense_type")
ggsave(paste0(qc_dir, "defense-expression-type.pdf"), height = 220, width = 120, unit = "mm")

# Suppl.: correlations between defense genes -----

gene_pairs %>% group_by(type) %>% summarize(n = n(), median_corr = median(corr))
pairwise.wilcox.test(gene_pairs$corr, gene_pairs$type)

# The four categories of the figure: a defense system against an iModulon, and either against pairs drawn across
# systems or across components. Random gene pairs stay in the table and in the test above, out of the panel.
pair_levels = c("Same iModulon", "Same defense system", "Different iModulons", "Different defense systems")
panel_correlations = gene_pairs %>%
  filter(type %in% pair_levels) %>%
  mutate(type = factor(type, levels = rev(pair_levels))) %>%
  ggplot(aes(x = corr, y = type)) +
  geom_violin(colour = "grey60", fill = "grey60", alpha = .3) +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.3, outlier.shape = NA) +
  xlim(-1, 1) +
  xlab("Correlation coefficient") +
  theme_figure()

panel_correlations

# Save the panel for 00-utilities/figure-panels.R (panel C of Suppl. Figure 2) -----

saveRDS(list(correlations = panel_correlations), paste0(panels_dir, "panels-imodulons-suppl.rds"))

# Tables -----

dataset_numbers %>% write_tsv(paste0(tables_dir, "dataset-numbers.tsv"))

# Panel C of Suppl. Figure 2: the pairs the panel draws, of the option it shows. The whole sweep is in the
# "gene_pairs" sheet of main-02de-imodulons-correlations.xlsx (04-imodulons/0-prep-imodulons.R)
gene_pairs %>% write_tsv(paste0(tables_dir, "suppl-02c-imodulons-gene-pairs.tsv.gz"))
