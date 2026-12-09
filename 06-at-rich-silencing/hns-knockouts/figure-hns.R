# The goal of this script is to test whether the AT-rich genes that co-vary with defense systems reflect H-NS silencing,
# using the H-NS knockouts of the E. coli K-12 compendium (0-prep-hns.R), with knockouts of other global
# regulators (Fis, Hfq, IHF) as controls:
#   a. log2 fold change of each GC content decile in the knockouts (AT-rich genes up only without H-NS)
#   b. log2 fold change of the K-12 defense systems (cas positive control: Pul et al. 2010, Mol Microbiol 75:1495)
#   c. genes that co-vary with defense systems across conditions are those derepressed without H-NS: Spearman rho
#      between r(system, gene) and the gene's log2 fold change, for each defense system (Picard-T across conditions;
#      PRECISE-1K samples; both independent of the knockouts)
#   d. GC content of the defense systems (median of their genes) vs all non-defense genes, K-12 and Picard-T strains,
#      with the upper bound of the AT-rich genes (K-12 deciles 1-2) used in a and c
#   e. defense systems co-vary with the AT-rich genes (GC decile 1; 03-gene-sets/0-prep-gene-sets.R):
#      percentile of each system's |r| with the AT-rich gene profile among all non-defense genes (50 = like any gene),
#      Picard-T across conditions (raw) and the iModulons compendia
#   f. the same per system against its GC content (Picard-T, raw), with the genes of the same GC content as reference:
#      do systems co-vary with the AT-rich genes beyond what their GC content predicts?
# Panels in the order of the argument: e, d and f (support: AT-rich correlation, AT-rich systems), a and c (knockouts:
# AT-rich genes derepressed, and they are the genes that co-vary with defense systems), b (systems derepressed).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

hns_file = paste0(tables_dir, "main-03ilm-hns-knockouts.xlsx")   # written by 0-prep-hns.R
genesets_file = paste0(tables_dir, "GENE-SETS.xlsx")   # written by 0-prep-gene-sets.R


at_deciles = c(1, 2)   # AT-rich genes (as in 0-prep-hns.R)

contrast_levels = c("delta-hns", "delta-hns (spike-in)", "delta-stpA delta-hns", "delta-fis (control)", "delta-hfq (control)", "delta-ihfA delta-infB (control)")
contrast_colors = c("delta-hns" = "#0F3C5F", "delta-hns (spike-in)" = "#619EBD", "delta-stpA delta-hns" = "#CA8258",
                    "delta-fis (control)" = "grey60", "delta-hfq (control)" = "grey75", "delta-ihfA delta-infB (control)" = "grey85")

# Load input data -----

gc_deciles = read_result_table(hns_file, "gc_deciles")
defense = read_result_table(hns_file, "defense") %>% mutate(across(c(gc, log2fc, percentile), as_number))
covariation = read_result_table(hns_file, "covariation") %>% mutate(rho = as_number(rho))
gc_genes = read_result_table(hns_file, "gc_genes") %>% mutate(gc = as_number(gc))
gc_systems = read_result_table(hns_file, "gc_systems") %>% mutate(across(c(gc, percentile), as_number))
at_coupling = read_result_table(hns_file, "at_coupling") %>% mutate(across(c(gc, corr, abs_percentile, gc_matched_percentile), as_number))
at_coupling_trend = read_result_table(hns_file, "at_coupling_trend") %>% mutate(across(c(gc, median_r, q25_r, q75_r), as_number))
at_rich_corr = read_result_table(genesets_file, "system_sets") %>%
  shown_option() %>%   # 00-utilities: display_samples, vignette_method
  filter(set_id == -1, adjustment == "raw") %>%   # GC decile 1 of the non-defense genes
  mutate(across(c(corr, background_percentile), as_number))

gc_deciles = gc_deciles %>% gather(key = contrast, value = log2fc, all_of(contrast_levels)) %>% mutate(log2fc = as_number(log2fc))
assertthat::assert_that(all(c(defense$contrast, covariation$contrast) %in% contrast_levels))

# Process the input data -----

# AT-rich genes go up without H-NS, not without Fis, Hfq or IHF
gc_deciles %>% filter(gc_decile %in% c(1, 10)) %>% select(gc_decile, contrast, log2fc) %>% spread(gc_decile, log2fc)

# Defense systems: log2 FC and percentile among all non-defense genes
defense %>% filter(Geneid == "system") %>% select(defense_system, contrast, log2fc, percentile) %>%
  mutate(log2fc = round(log2fc, 2), percentile = round(percentile)) %>% unite(value, log2fc, percentile, sep = " / ") %>% spread(contrast, value)

# Co-variation vs derepression: per contrast and gene subset, median rho and sign test across defense systems
covariation %>%
  group_by(dataset, genes, contrast) %>%
  summarize(n_systems = n(), median_rho = median(rho), share_positive = mean(rho > 0),
            p_sign = binom.test(sum(rho > 0), n())$p.value, .groups = "drop") %>%
  arrange(dataset, genes, factor(contrast, levels = contrast_levels)) %>%
  print(n = 40)

# Paired across systems: H-NS contrast vs the Fis control (Picard-T, AT-rich genes)
covariation %>% filter(dataset == "Picard-T", genes == "AT-rich genes", contrast %in% c("delta-hns", "delta-fis (control)")) %>%
  select(genome, defense_system, contrast, rho) %>% spread(contrast, rho) %>%
  with(wilcox.test(`delta-hns`, `delta-fis (control)`, paired = TRUE))

# GC content of the defense systems: percentile among the non-defense genes of their genome (50 = like any gene)
gc_systems %>%
  group_by(dataset) %>%
  summarize(n_systems = n(), median_gc = median(gc), median_percentile = median(percentile),
            below_20 = mean(percentile < 20), wilcox_p = wilcox.test(percentile, mu = 50, exact = FALSE)$p.value)

# Defense systems vs the AT-rich genes: percentile of |r| among all non-defense genes (50 = like any gene)
at_rich_corr %>%
  group_by(dataset, adjustment) %>%
  summarize(n_systems = n(), median_corr = median(corr), share_positive = mean(corr > 0), median_percentile = median(background_percentile),
            above_95 = mean(background_percentile > 95),
            binom_p = binom.test(sum(background_percentile > 95), n(), p = 0.05)$p.value, .groups = "drop")

# Generate the plots -----

# median GC content of each decile, as axis labels (AT-rich decile 1 to GC-rich decile 10)
decile_gc = gc_deciles %>% distinct(gc_decile, gc_median) %>% arrange(gc_decile) %>%
  mutate(label = paste0(gc_decile, "\n", round(100 * as_number(gc_median)), "%"))
decile_gc

panel_a = gc_deciles %>%
  mutate(contrast = factor(contrast, levels = contrast_levels)) %>%
  ggplot(aes(x = gc_decile, y = log2fc, color = contrast)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_line(linewidth = 0.5) +
  scale_color_manual(values = contrast_colors) +
  scale_x_continuous(breaks = 1:10, labels = c("1\nAT-rich", 2:9, "10\nGC-rich")) +   # the deciles are per genome, so the
  xlab("GC content decile (non-defense genes)") +                                     # median GC of a decile is not shown
  ylab("Median log2 FC\n(knockout vs wild type)") +
  guides(color = guide_legend(title = "Knockout\n(vs wild type)", ncol = 1)) +   # the knockout colours, shared with panel b
  theme_minimal() +
  theme(legend.position = "bottom", legend.title = element_text(size = 6), legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), text = element_text(size = 6))

panel_b = defense %>%
  filter(Geneid == "system") %>%
  arrange(desc(log2fc)) %>%
  mutate(contrast = factor(contrast, levels = rev(contrast_levels)),
         defense_system = str_remove(str_remove(defense_system, "^NP_"), "_[0-9]+$") %>%   # short subtype: CAS I-E, RM type IV
           str_replace("_Class[0-9]-Subtype-", " ") %>% str_replace("_Type_", " type ") %>% str_replace_all("_", " "),
         defense_system = paste0(defense_system, "\nGC ", round(100 * gc), "%")) %>%
  mutate(defense_system = factor(defense_system, levels = unique(defense_system))) %>%
  ggplot(aes(x = log2fc, y = contrast, fill = contrast)) +   # bars, as Figure 3g; knockout colours as in a
  geom_col(alpha = 0.9, width = 0.75) +
  geom_vline(xintercept = 0, color = "grey50", linewidth = 0.2) +
  scale_fill_manual(values = contrast_colors) +
  facet_wrap(~defense_system, nrow = 2) +
  xlab("Log2 FC of the defense system (median of its genes)") +
  theme_minimal() +
  theme(legend.position = "none", axis.title.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        text = element_text(size = 6))

panel_c = covariation %>%
  filter(genes == "AT-rich genes") %>%
  mutate(contrast = factor(contrast, levels = rev(contrast_levels))) %>%
  ggplot(aes(x = rho, y = contrast)) +
  geom_vline(xintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_violin(color = "grey85", fill = "grey85", alpha = .2, data = . %>% filter(dataset == "Picard-T")) +
  geom_boxplot(aes(color = contrast), width = 0.15, outlier.shape = NA, data = . %>% filter(dataset == "Picard-T")) +
  geom_point(shape = 4, size = 0.8, color = "black", data = . %>% filter(dataset == "iModulons")) +
  scale_color_manual(values = contrast_colors) +
  xlab("Co-variation with defense systems\nvs knockout log2 FC (Spearman rho,\nAT-rich genes; x: PRECISE-1K)") +
  theme_minimal() +
  theme(legend.position = "none", axis.title.y = element_blank(), panel.grid.minor = element_blank(), text = element_text(size = 6))

# As Figure 3i: all non-defense genes (grey), overlaid with the distribution of the defense systems (outline) and the
# systems as points; dashed line: upper GC bound of the AT-rich genes (K-12 deciles 1-2)
at_rich_max = gc_deciles %>% filter(gc_decile == max(at_deciles)) %>% pull(gc_max) %>% as_number() %>% unique()
gc_rows = c("E. coli K-12", "Picard-T")

panel_d = gc_systems %>%
  mutate(dataset = factor(dataset, levels = rev(gc_rows))) %>%
  ggplot() +
  geom_violin(aes(x = gc, y = dataset), color = "grey80", fill = "grey80", alpha = .2, scale = "width",
              data = gc_genes %>% filter(is.na(defense_system)) %>% mutate(dataset = factor(dataset, levels = rev(gc_rows)))) +
  geom_violin(aes(x = gc, y = dataset), fill = NA, scale = "width") +
  geom_jitter(aes(x = gc, y = dataset), height = 0.2, width = 0, size = 0.5, color = "grey40") +
  geom_vline(xintercept = at_rich_max, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  xlab("GC content\n(defense systems: median of their genes)") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), text = element_text(size = 6))

at_rows = c("Picard-T (raw)", "iModulons")
panel_e = at_rich_corr %>%
  mutate(row = ifelse(dataset == "Picard-T", paste0("Picard-T (", adjustment, ")"), dataset)) %>%
  filter(row %in% at_rows) %>%
  mutate(row = factor(row, levels = rev(at_rows)), direction = ifelse(corr > 0, "positive r", "negative r")) %>%
  ggplot(aes(x = background_percentile, y = row)) +
  geom_vline(xintercept = c(50, 95), color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_violin(fill = NA, scale = "width") +
  geom_jitter(aes(color = direction), height = 0.2, width = 0, size = 0.3) +
  scale_color_manual(values = c("positive r" = "#0F3C5F", "negative r" = "#CA8258")) +
  xlab("Co-variation with the AT-rich genes\n(percentile of |r| among all genes)") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), legend.position = "bottom", legend.title = element_blank(), legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), text = element_text(size = 6))

# f. r of each defense system with the AT-rich genes across conditions (Picard-T, raw) against its GC content; grey: the
# non-defense genes (median and IQR per GC bin), systems of BW25113 (K-12) in blue. Systems on the grey line co-vary
# with the AT-rich genes as genes of the same GC content do.
gc_limits = range(gc_genes$gc[gc_genes$dataset == "Picard-T"])
panel_f = at_coupling %>%
  mutate(k12 = genome == "BW25113") %>%
  ggplot(aes(x = gc)) +
  geom_ribbon(aes(ymin = q25_r, ymax = q75_r), data = at_coupling_trend, fill = "grey85") +
  geom_line(aes(y = median_r), data = at_coupling_trend, color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.2) +
  geom_vline(xintercept = at_rich_max, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_point(aes(y = corr), size = 0.3, color = "grey40", data = . %>% filter(!k12)) +
  geom_point(aes(y = corr), size = 0.9, color = "#0F3C5F", data = . %>% filter(k12)) +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  coord_cartesian(xlim = gc_limits) +
  xlab("GC content\n(defense systems: median of their genes)") +
  ylab("r with AT-rich genes\n(GC decile 1)") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), text = element_text(size = 6))

(panel_e | panel_d | panel_f) / (panel_a | panel_c) / panel_b + plot_layout(heights = c(0.8, 1, 1.1))

ggsave(paste0(qc_dir, "hns-vignette.pdf"), height = 170, width = 180, unit = "mm")

# Figure 3 version of d: the Picard-T strains only, the systems of BW25113 (the K-12 strain of the collection, whose
# systems are those of the knockouts in b) highlighted and named by their type (the system name reads
# <strain>-contig_<n>_<subtype>_<n>, e.g. BW25113-contig_1_CAS_Class1-Subtype-I-E_11). Jitter drawn once, so that
# labels sit on their points; labels repelled when ggrepel is installed.
k12_strain = "BW25113"
set.seed(1)
picard_systems = gc_systems %>%
  filter(dataset == "Picard-T") %>%
  mutate(k12 = genome == k12_strain,
         y = 1 + runif(n(), -0.25, 0.25),
         label = ifelse(k12, str_extract(str_remove(defense_system, "^.*-contig_[0-9]+_"), "^[^_]+"), NA))
if (!any(picard_systems$k12)) warning(sprintf("%s: no defense system in the Picard-T table, nothing highlighted", k12_strain))
panel_d_picard = picard_systems %>%
  ggplot() +
  geom_violin(aes(x = gc, y = 1), color = "grey80", fill = "grey80", alpha = .2, scale = "width",
              data = gc_genes %>% filter(dataset == "Picard-T", is.na(defense_system))) +
  geom_violin(aes(x = gc, y = 1), fill = NA, scale = "width") +
  geom_point(aes(x = gc, y = y), size = 0.3, color = "grey60", data = . %>% filter(!k12)) +
  geom_point(aes(x = gc, y = y), size = 0.9, color = "#0F3C5F", data = . %>% filter(k12)) +
  geom_vline(xintercept = at_rich_max, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  scale_x_continuous(breaks = c(0.3, 0.5, 0.7), labels = function(x) paste0(round(100 * x), "%")) +
  xlab("GC content (median per system)") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        text = element_text(size = 6))

# Save the panels for 00-utilities/figure-panels.R (I, L and M of Figure 3) -----

saveRDS(list(a = panel_a, b = panel_b, c = panel_c, d = panel_d, d_picard = panel_d_picard, e = panel_e, f = panel_f), paste0(panels_dir, "panels-hns.rds"))
