# The goal of this script is to show defense systems as coherent but complex TUs (Figure 2f-g of the revision):
# (f) gene pairs of the same defense system and of different defense systems, against all pairs of genes of the same
#     TU and random gene pairs (the original Figure 2h with the genome-wide TU reference); the split of same-system
#     pairs by TU relationship (same TU / different TU, same strand / opposite strands; Reviewer 1, 3a) is printed and
#     drawn as a supplementary panel
# (g) top: TU structure of the defense systems (single gene, single TU, several TUs; share of all systems, coloured by
#     defense category); bottom: correlation of the gene pairs of a system on the same TU vs on different TUs, with the
#     paired test per system split across TUs (Reviewer 1, 3a)
# (h) regulation between TUs, CRISPR-Cas: pairs of Cas genes without cas3, cas3 with genes of its own TU, cas3 with
#     genes on other TUs (Reviewer 1, 3b)
# (i) uncoupling within one TU, the NILS08 CBASS: correlation matrix over the genes of its TU (Reviewer 2, 2)
# Supplementary: the one-point-per-system scatter, gene cohesion, and the original Cas3 panel.
# Supplementary: cohesion of each gene with the rest of its system (shared vs own TU, Cas3 and NILS08 CBASS Jab marked;
#     Reviewer 1, 3b; Reviewer 2, 2; Reviewer 3, 13) and the original Cas3 panel (Cas gene pairs with / without cas3)
# Correlations: 05-defense-tu-correlations.R computes every option; panels f-h show pair_method, pair_adjustment and
# display_samples (00-utilities), raw as Figure 2 shows co-expression as observed; i shows locus_method. All options:
# main-02fghi-correlation-options.tsv (median r per pair type and option).
# The panels are saved for Figure 2 (00-utilities/figure-panels.R draws them: F to I).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions (locus panels)

pair_correlations_table = paste0(tables_dir, "E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz")   # 05-defense-tu-correlations.R
defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")   # written by 04-defense-tu-tables.R

pair_method = figure2_method           # panels f-h (00-utilities: Pearson, genome-wide distributions, as the preprint)
pair_adjustment = figure2_adjustment   # panels f-h (00-utilities: raw)
# The example locus is drawn without cbass_excluded_run (00-utilities), as version b of Suppl. Figure 3B.
# figure2_method (panel i): 00-utilities (Pearson, as the rest of Figure 2 and as Suppl. Figure 3B, which draws this
#   same locus pair by pair. The two disagreed - this panel on Spearman, the supplement on Pearson - so no coefficient
#   of this matrix could be found above the diagonal of that one. Pearson is what the supplement is there to test:
#   it shows the pairs with and without the condition that drives them, which a rank coefficient hides rather than
#   answers. 04-check-cbass-correlations.R prints both)
within_tu_example = c(reference = "NILS08", defense_annotation = "CBASS__Jab")   # the within-TU example (i): the system of this gene
locus_labels = c("NILS08-contig_1_3361" = "HNH", "NILS08-contig_1_3362" = "SAVED", "NILS08-contig_1_3363" = "Cyclase",
                 "NILS08-contig_1_3364" = "ThiF", "NILS08-contig_1_3365" = "JAB")   # display labels, as 02-transcriptional-units/cbass-locus/03-suppl-figure-3b-cbass-pairs.R
tu_structure_labels = c("single gene" = "Single\ngene", "single TU" = "Single\nTU", "split (same strand)" = "Several\nTUs",
                        "split (opposite-strand insertion)" = "Several\nTUs", "split (both strands)" = "Several\nTUs")

pair_labels = c("Same TU" = "Same system, same TU",
                "Different TU, same strand" = "Same system, different TU",
                "Opposite strands" = "Same system, opposite strands",
                "Different defense systems" = "Different defense systems",
                "Same TU (genome)" = "Same TU, all genes",
                "Co-localized genes" = "Co-localized genes",
                "Adjacent, across TU boundary (genome)" = "Adjacent TUs, all genes",
                "Random gene pairs" = "Random gene pairs")

# Load input data -----

pair_options = read_tsv(pair_correlations_table) %>% filter(type %in% names(pair_labels))
pair_correlations = pair_options %>% filter(samples == display_samples, method == pair_method, adjustment == pair_adjustment)
systems = readxl::read_excel(defense_tus_file, sheet = "systems")
defense_genes = readxl::read_excel(defense_tus_file, sheet = "genes") %>%
  filter(defense_gene) %>%
  select(reference, Geneid, sys_id, defense_annotation, tu_id, tu_position, tu_n_genes)

# Process the input data -----

pair_correlations = pair_correlations %>%
  add_count(type, name = "n_pairs") %>%
  mutate(label = paste0(pair_labels[type], " (", n_pairs, ")"),
         label = fct_reorder(label, match(type, names(pair_labels)), .desc = TRUE))

# (h) Pair-level comparison, as in the original panel
pair_correlations %>% group_by(type) %>% summarize(n_pairs = n(), n_groups = length(unique(group)), median_corr = round(median(corr), 3))
pairwise.wilcox.test(pair_correlations$corr, pair_correlations$type, p.adjust.method = "BH")

# System-level check (pairs of a system are not independent): per-system median, same TU vs different TU (same strand), paired
system_split = pair_correlations %>%
  filter(type %in% c("Same TU", "Different TU, same strand")) %>%
  group_by(group, type) %>%
  summarize(corr = median(corr), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = corr) %>%
  filter(!is.na(`Same TU`), !is.na(`Different TU, same strand`))
system_split
wilcox.test(system_split$`Same TU`, system_split$`Different TU, same strand`, paired = TRUE)

# (i) Gene cohesion: mean correlation of each gene with the other genes of its system (systems with > 2 genes)
gene_cohesion = pair_correlations %>%
  filter(type %in% c("Same TU", "Different TU, same strand", "Opposite strands")) %>%
  select(sys_id = group, Gene1, Gene2, corr) %>%
  { rbind(., rename(., Gene1 = Gene2, Gene2 = Gene1)) } %>%
  group_by(sys_id, Geneid = Gene1) %>%
  summarize(cohesion = mean(corr), n_partners = n(), .groups = "drop") %>%
  left_join(defense_genes %>% select(Geneid, reference, defense_annotation, tu_id, tu_position, tu_n_genes)) %>%
  left_join(systems %>% select(sys_id, type, n_genes, tu_structure)) %>%
  filter(n_genes > 2) %>%
  group_by(sys_id) %>%
  mutate(own_tu = !(tu_id %in% tu_id[duplicated(tu_id)]),
         least_cohesive = cohesion == min(cohesion),
         system_median = median(cohesion)) %>%
  ungroup() %>%
  mutate(highlight = case_when(grepl("^cas3", defense_annotation) ~ "Cas3",
                               defense_annotation == "CBASS__Jab" & reference == "NILS08" ~ "CBASS Jab (NILS08)",
                               TRUE ~ "Other genes"))

gene_cohesion %>% filter(least_cohesive) %>% count(own_tu)
# Candidates for the 'own TU' example of panel g (Cas3 so far): annotations recurrently on their own TU, by how often
# they are the least cohesive gene of their system and across how many strains
gene_cohesion %>%
  filter(own_tu) %>%
  group_by(type, defense_annotation) %>%
  summarize(n_genes = n(), n_strains = n_distinct(reference), median_cohesion = round(median(cohesion), 2), share_least_cohesive = mean(least_cohesive),
            median_system_cohesion = round(median(system_median), 2), .groups = "drop") %>%
  arrange(desc(n_strains), median_cohesion) %>%
  print(n = 30)
gene_cohesion %>% filter(highlight != "Other genes") %>% select(sys_id, defense_annotation, own_tu, cohesion, system_median, least_cohesive) %>% arrange(sys_id)
gene_cohesion %>% filter(grepl("^cas", defense_annotation)) %>% group_by(cas3 = highlight == "Cas3") %>% summarize(n = n(), median_cohesion = median(cohesion))
wilcox.test(cohesion ~ highlight == "Cas3", data = gene_cohesion %>% filter(grepl("^cas", defense_annotation)))

# Generate the plots -----

# Supplementary: the TU-resolved version (all categories)
panel_h_tu = pair_correlations %>%
  ggplot(aes(x = corr, y = label)) +
  geom_violin(colour = "grey60", fill = "grey60", alpha = .3) +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.3, outlier.shape = NA) +
  xlim(-1, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        text = element_text(size = 6),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

panel_h_tu
ggsave(paste0(qc_dir, "defense-tu-pairs.pdf"), panel_h_tu, height = 50, width = 80, unit = "mm")

# (f) Four categories: same defense system (all TU relationships), different defense systems, same TU (all genes),
# random gene pairs; defense pairs in navy, genome-wide references in grey
f_groups = c("Same defense system" = "defense", "Different defense systems" = "defense", "Same TU, all genes" = "genome",
             "Co-localized genes" = "genome", "Random gene pairs" = "genome")
f_pairs = pair_correlations %>%
  mutate(category = case_when(type %in% c("Same TU", "Different TU, same strand", "Opposite strands") ~ "Same defense system",
                              type == "Different defense systems" ~ "Different defense systems",
                              type == "Same TU (genome)" ~ "Same TU, all genes",
                              type == "Co-localized genes" ~ "Co-localized genes",
                              type == "Random gene pairs" ~ "Random gene pairs")) %>%
  filter(!is.na(category)) %>%
  add_count(category, name = "n_category") %>%
  mutate(group_kind = f_groups[category],
         label = factor(paste0(category, " (", n_category, ")")),
         label = fct_reorder(label, match(category, names(f_groups)), .desc = TRUE))
f_pairs %>% group_by(category) %>% summarize(n_pairs = n(), median_corr = round(median(corr), 3), .groups = "drop")
pairwise.wilcox.test(f_pairs$corr, f_pairs$category, p.adjust.method = "BH")

# Significance brackets, as in the original panel (Wilcoxon on pairs, BH over the comparisons shown): same vs different
# defense systems, different defense systems vs random pairs, same defense system vs same TU (all genes) and vs
# co-localized genes (distance-matched, 05)
f_tests = tibble(group1 = c("Same defense system", "Different defense systems", "Same defense system", "Same defense system"),
                 group2 = c("Different defense systems", "Random gene pairs", "Same TU, all genes", "Co-localized genes")) %>%
  filter(group1 %in% f_pairs$category, group2 %in% f_pairs$category) %>%
  mutate(p = map2_dbl(group1, group2, ~ wilcox.test(f_pairs$corr[f_pairs$category == .x], f_pairs$corr[f_pairs$category == .y])$p.value),
         padj = p.adjust(p, method = "BH"),
         stars = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "n.s."),
         y1 = map_int(group1, ~ which(str_starts(levels(f_pairs$label), fixed(paste0(.x, " ("))))),   # y position of each category's row
         y2 = map_int(group2, ~ which(str_starts(levels(f_pairs$label), fixed(paste0(.x, " ("))))),
         x = 1.06 + 0.11 * (row_number() - 1))
f_tests

panel_h = f_pairs %>%
  ggplot(aes(x = corr, y = label, colour = group_kind, fill = group_kind)) +
  geom_violin(alpha = .3) +
  geom_boxplot(fill = NA, width = 0.3, outlier.shape = NA) +
  scale_colour_manual(values = c("defense" = "#0F3C5F", "genome" = "grey50"), guide = "none") +
  scale_fill_manual(values = c("defense" = "#0F3C5F", "genome" = "grey60"), guide = "none") +
  geom_segment(aes(x = x, xend = x, y = y1, yend = y2), colour = "black", linewidth = 0.2, inherit.aes = FALSE, data = f_tests) +
  geom_segment(aes(x = x - 0.02, xend = x, y = y1, yend = y1), colour = "black", linewidth = 0.2, inherit.aes = FALSE, data = f_tests) +
  geom_segment(aes(x = x - 0.02, xend = x, y = y2, yend = y2), colour = "black", linewidth = 0.2, inherit.aes = FALSE, data = f_tests) +
  geom_text(aes(x = x + 0.015, y = (y1 + y2) / 2, label = stars), hjust = 0, size = 1.8, inherit.aes = FALSE, data = f_tests) +
  scale_x_continuous(limits = c(-1, max(f_tests$x) + 0.08), breaks = seq(-1, 1, 0.5)) +
  coord_cartesian(clip = "off") +   # stars beyond the last bracket stay visible
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
panel_h

# (g, top) Cohesion by TU relationship: genes sharing a TU with the rest of their system vs genes on their own TU;
# Cas3 and the NILS08 CBASS Jab as points
gene_cohesion %>% group_by(own_tu) %>% summarize(n_genes = n(), median_cohesion = median(cohesion), .groups = "drop")
wilcox.test(cohesion ~ own_tu, data = gene_cohesion)
tu_labels = gene_cohesion %>% count(own_tu) %>% mutate(label = paste0(ifelse(own_tu, "Own TU", "Shared TU"), " (", n, ")")) %>% select(own_tu, label) %>% deframe()

panel_i_cohesion = gene_cohesion %>%
  mutate(tu = factor(tu_labels[as.character(own_tu)], levels = rev(tu_labels[c("FALSE", "TRUE")]))) %>%
  ggplot(aes(x = cohesion, y = tu)) +
  geom_violin(colour = "grey50", fill = "grey60", alpha = .3) +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.25, outlier.shape = NA) +
  geom_point(aes(colour = highlight), size = 0.8, position = position_jitter(height = 0.1, width = 0, seed = 1), data = . %>% filter(highlight != "Other genes")) +
  scale_colour_manual(values = c("Cas3" = "#CA8258", "CBASS Jab (NILS08)" = "#0F3C5F"), name = NULL) +
  xlim(-1, 1) +
  xlab("Mean correlation with the\nother genes of its system") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), legend.position = "bottom", legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
panel_i_cohesion

# (h) Regulation between TUs, CRISPR-Cas: gene pairs of the CRISPR-Cas systems, Cas genes without cas3, cas3 with the
# genes called on the same TU, cas3 with genes on other TUs (Reviewer 1, 3b). cas3 has its own promoter, which a TU
# map from coverage can merge with the casA operon when transcription runs through. Brackets: each cas3 group against
# the other Cas pairs (Wilcoxon on pairs, BH).
cas_groups = c("Cas, without cas3" = "grey", "cas3, same TU" = "same", "cas3, other TU" = "different")
cas_pairs = pair_correlations %>%
  filter(type %in% c("Same TU", "Different TU, same strand", "Opposite strands")) %>%
  semi_join(systems %>% filter(type == "Cas"), by = c("group" = "sys_id")) %>%
  left_join(defense_genes %>% select(Gene1 = Geneid, annotation1 = defense_annotation), by = "Gene1") %>%
  left_join(defense_genes %>% select(Gene2 = Geneid, annotation2 = defense_annotation), by = "Gene2") %>%
  mutate(with_cas3 = grepl("^cas3", annotation1) | grepl("^cas3", annotation2),
         set = case_when(!with_cas3 ~ "Cas, without cas3", type == "Same TU" ~ "cas3, same TU", TRUE ~ "cas3, other TU")) %>%
  add_count(set, name = "n_set") %>%
  mutate(label = factor(paste0(set, " (", n_set, ")")), label = fct_reorder(label, match(set, names(cas_groups)), .desc = TRUE))
cas_pairs %>% group_by(set) %>% summarize(n_pairs = n(), n_systems = n_distinct(group), median_corr = median(corr), .groups = "drop")
cas_tests = tibble(group1 = c("Cas, without cas3", "Cas, without cas3"), group2 = c("cas3, same TU", "cas3, other TU")) %>%   # cas3 against the rest, by TU call
  filter(group1 %in% cas_pairs$set, group2 %in% cas_pairs$set) %>%
  mutate(p = map2_dbl(group1, group2, ~ wilcox.test(cas_pairs$corr[cas_pairs$set == .x], cas_pairs$corr[cas_pairs$set == .y])$p.value),
         padj = p.adjust(p, method = "BH"),
         stars = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "n.s."),
         y1 = map_int(group1, ~ which(str_starts(levels(cas_pairs$label), fixed(paste0(.x, " ("))))),   # y position of each group's row
         y2 = map_int(group2, ~ which(str_starts(levels(cas_pairs$label), fixed(paste0(.x, " ("))))),
         x = 1.08 + 0.14 * (row_number() - 1))
cas_tests

panel_h_cas = cas_pairs %>%
  ggplot(aes(x = corr, y = label, colour = set, fill = set)) +
  geom_violin(alpha = .3) +
  geom_boxplot(fill = NA, width = 0.3, outlier.shape = NA) +
  geom_segment(aes(x = x, xend = x, y = y1, yend = y2), colour = "black", linewidth = 0.2, inherit.aes = FALSE, data = cas_tests) +
  geom_segment(aes(x = x - 0.02, xend = x, y = y1, yend = y1), colour = "black", linewidth = 0.2, inherit.aes = FALSE, data = cas_tests) +
  geom_segment(aes(x = x - 0.02, xend = x, y = y2, yend = y2), colour = "black", linewidth = 0.2, inherit.aes = FALSE, data = cas_tests) +
  geom_text(aes(x = x + 0.015, y = (y1 + y2) / 2, label = stars), hjust = 0, size = 1.8, inherit.aes = FALSE, data = cas_tests) +
  coord_cartesian(clip = "off") +
  scale_colour_manual(values = c("Cas, without cas3" = "grey50", "cas3, same TU" = "#0F3C5F", "cas3, other TU" = "#3F8C9E"), guide = "none") +   # TU colours of g
  scale_fill_manual(values = c("Cas, without cas3" = "grey60", "cas3, same TU" = "#0F3C5F", "cas3, other TU" = "#3F8C9E"), guide = "none") +
  scale_x_continuous(limits = c(-1, max(c(1, cas_tests$x)) + 0.1), breaks = seq(-1, 1, 0.5)) +
  labs(x = "Correlation coefficient\n(gene pairs, CRISPR-Cas systems)", title = "CRISPR-Cas") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), plot.title = element_text(size = 6, hjust = 0), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())
panel_h_cas

# Supplementary: the original Cas3 panel (pairs with / without cas3, coloured by TU relationship)
panel_i_cas3 = cas_pairs %>%
  mutate(set2 = factor(ifelse(with_cas3, "Pairs with cas3", "Pairs without cas3"), levels = c("Pairs without cas3", "Pairs with cas3")),
         tu = ifelse(type == "Same TU", "Same TU", "Different TU")) %>%
  ggplot(aes(x = corr, y = set2)) +
  geom_boxplot(colour = "grey30", fill = NA, width = 0.4, outlier.shape = NA, linewidth = 0.3) +
  geom_jitter(aes(colour = tu), height = 0.15, width = 0, size = 0.3) +
  scale_colour_manual(values = c("Same TU" = "grey60", "Different TU" = "#3F8C9E"), name = NULL) +
  xlim(-1, 1) +
  xlab("Correlation coefficient") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), legend.position = "bottom", legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
panel_i_cas3

# (g) Regulation between TUs, one point per system split across TUs: median correlation of its gene pairs on the same TU
# (x) against its pairs on different TUs (y; same strand or opposite strands). The system is the unit (pairs of a system
# are not independent); below the diagonal, genes on different TUs of one system co-vary less (paired Wilcoxon).
# CRISPR-Cas systems highlighted (cas3 on its own TU, Reviewer 1, 3b).
tu_split = pair_correlations %>%
  filter(type %in% c("Same TU", "Different TU, same strand", "Opposite strands")) %>%
  mutate(tu = ifelse(type == "Same TU", "same_tu", "different_tu")) %>%
  group_by(sys_id = group, tu) %>%
  summarize(corr = median(corr), n_pairs = n(), .groups = "drop") %>%
  pivot_wider(names_from = tu, values_from = c(corr, n_pairs)) %>%
  filter(!is.na(corr_same_tu), !is.na(corr_different_tu)) %>%
  left_join(systems %>% select(sys_id, reference, type, subtype, n_genes, tu_structure), by = "sys_id") %>%
  mutate(highlight = ifelse(type == "Cas", "CRISPR-Cas", "Other systems"))
tu_split_test = wilcox.test(tu_split$corr_same_tu, tu_split$corr_different_tu, paired = TRUE)
tu_split %>% summarize(n_systems = n(), below_diagonal = mean(corr_different_tu < corr_same_tu),
                       median_same_tu = median(corr_same_tu), median_different_tu = median(corr_different_tu), p_paired_wilcoxon = tu_split_test$p.value)
tu_split %>% arrange(corr_different_tu - corr_same_tu) %>% select(reference, sys_id, type, subtype, corr_same_tu, corr_different_tu, n_pairs_same_tu, n_pairs_different_tu) %>% print(n = 15)

g_label = sprintf("%d systems split across TUs\nbelow the diagonal: %d%%\npaired Wilcoxon p = %s",
                  nrow(tu_split), round(100 * mean(tu_split$corr_different_tu < tu_split$corr_same_tu)), signif(tu_split_test$p.value, 2))
panel_g = tu_split %>%
  arrange(highlight == "CRISPR-Cas") %>%
  ggplot(aes(x = corr_same_tu, y = corr_different_tu, colour = highlight)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.2, colour = "grey40") +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_point(size = 0.8, alpha = 0.8) +
  scale_colour_manual(values = c("CRISPR-Cas" = "#CA8258", "Other systems" = "grey50"), name = NULL) +
  coord_equal(xlim = c(-1, 1), ylim = c(-1, 1)) +
  labs(x = "Median r, pairs on the same TU", y = "Median r, pairs on different TUs", subtitle = g_label) +
  theme_minimal() +
  theme(text = element_text(size = 6), plot.subtitle = element_text(size = 5.5), legend.position = "bottom", legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank())
panel_g
ggsave(paste0(qc_dir, "defense-tu-split.pdf"), panel_g, height = 60, width = 55, unit = "mm")
panel_g_split = panel_g

# (i) Uncoupling within one TU: correlation matrix over the genes on the system's TUs (defense genes and the genes they
# share their TUs with), raw, across conditions. Spearman, as the reviewer pairs plot (03-suppl-figure-3b-cbass-pairs.R): with ~12
# conditions, Pearson follows a single extreme condition (NILS08, M9 overnight: two discordant runs, JAB -1.2 and -5.4;
# with it, JAB is anti-correlated with the TU, r -0.5 to -0.8; without it, positive; 02-transcriptional-units/cbass-locus/04-check-cbass-correlations.R)
locus_expression = picardt_expression(display_samples)   # 00-utilities: conditions or runs
all_genes = readxl::read_excel(defense_tus_file, sheet = "genes")
locus_of = function(system){
  tus = all_genes %>% filter(sys_id == system) %>% pull(tu_id) %>% unique()
  all_genes %>%
    filter(tu_id %in% tus) %>%
    transmute(reference, Geneid, tu_id, Start = as.numeric(Start), label = locus_label(defense_annotation, gene_name, product)) %>%
    mutate(label = coalesce(unname(locus_labels[Geneid]), label))
}
system_title = function(system){
  x = systems %>% filter(sys_id == system)
  paste0(short_subtype(x$subtype), ", ", x$reference)   # 00-utilities
}
within_system = all_genes %>% filter(reference == within_tu_example[["reference"]], defense_annotation == within_tu_example[["defense_annotation"]]) %>% pull(sys_id)
examples = c(within = within_system[1])
examples
# The locus is drawn on the conditions WITHOUT the run Suppl. Figure 3B singles out (cbass_excluded_run,
# 00-utilities): that one M9 overnight run carries the whole negative correlation of JAB with the rest of the locus,
# and the supplement is there to show it. Drawn with the run, this panel says the opposite of the supplement that
# supports it: JAB at -0.5 to -0.8 here against +0.5 to +0.6 there.
example_expression = conditions_without_run(picardt_expression("runs"))   # 00-utilities/expression.R
example_panels = map(examples, function(system){
  locus = locus_of(system)
  plot_locus_correlations(locus, example_expression %>% filter(reference == unique(locus$reference)) %>% select(sample, Geneid, clr), method = figure2_method,
                          title = paste0(system_title(system), "\n(", ifelse(n_distinct(locus$tu_id) == 1, "one TU", paste(n_distinct(locus$tu_id), "TUs")), ")"))
})
example_panels$within

# (g, top) TU structure of the defense systems: share of all systems that are single genes, on a single TU or on several
# TUs (any kind of split: same strand, both strands, opposite-strand insertion), coloured by defense category (00-utilities)
structure = systems %>%
  filter(tu_structure != "not on TU map") %>%
  mutate(structure = factor(tu_structure_labels[tu_structure], levels = unique(tu_structure_labels)), category = defense_category(type))
structure %>% count(tu_structure) %>% mutate(share = n / sum(n))   # kinds of split, for the text
structure_counts = structure %>% count(structure, category) %>% mutate(share = n / sum(n))
structure_totals = structure_counts %>% group_by(structure) %>% summarize(n = sum(n), share = sum(share), .groups = "drop")
structure_totals

panel_g_structure = structure_counts %>%
  ggplot(aes(x = structure, y = 100 * share)) +
  geom_col(aes(fill = category), width = 0.7, alpha = 0.9) +
  geom_text(aes(label = paste0(round(100 * share), "%\n(", n, ")")), vjust = -0.2, size = 1.6, lineheight = 0.9, data = structure_totals) +
  scale_fill_manual(values = defense_category_colors, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = paste0("Defense systems\n(%, n = ", nrow(structure), ")")) +
  theme_minimal() +
  theme(text = element_text(size = 6), plot.subtitle = element_text(size = 5.5), legend.position = "bottom", legend.key.size = unit(2, "mm"),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

# (g, bottom) Gene pairs of a system on the same TU vs on different TUs (same strand or opposite strands); the test is
# per system split across TUs (paired Wilcoxon, tu_split above), pairs of a system not being independent
within_between = pair_correlations %>%
  filter(type %in% c("Same TU", "Different TU, same strand", "Opposite strands")) %>%
  mutate(tu = factor(ifelse(type == "Same TU", "Same TU", "Different TUs"), levels = c("Different TUs", "Same TU"))) %>%
  add_count(tu, name = "n_tu") %>%
  mutate(label = factor(paste0(tu, " (", n_tu, ")")), label = fct_reorder(label, as.integer(tu)))
pairs_label = sprintf("Per system split across TUs\n(n = %d), paired Wilcoxon %s", nrow(tu_split),
                      case_when(tu_split_test$p.value < 0.001 ~ "***", tu_split_test$p.value < 0.01 ~ "**", tu_split_test$p.value < 0.05 ~ "*", TRUE ~ "n.s."))
panel_g_pairs = within_between %>%
  ggplot(aes(x = corr, y = label, colour = tu, fill = tu)) +
  geom_violin(alpha = .3) +
  geom_boxplot(fill = NA, width = 0.3, outlier.shape = NA) +
  scale_colour_manual(values = c("Same TU" = "#0F3C5F", "Different TUs" = "#3F8C9E"), guide = "none") +
  scale_fill_manual(values = c("Same TU" = "#0F3C5F", "Different TUs" = "#3F8C9E"), guide = "none") +
  xlim(-1, 1) +
  labs(x = "Correlation coefficient\n(gene pairs, same system)", subtitle = pairs_label) +
  theme_minimal() +
  theme(axis.title.y = element_blank(), text = element_text(size = 6), plot.subtitle = element_text(size = 5.5), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())
panel_g_structure / panel_g_pairs

saveRDS(list(h = panel_h, g_structure = panel_g_structure, g_pairs = panel_g_pairs, h_cas = panel_h_cas, i_within = example_panels$within,
             g_split = panel_g_split, i_cohesion = panel_i_cohesion, i_cas3 = panel_i_cas3),
        paste0(panels_dir, "panels-tu.rds"))   # F to I of Figure 2 (g_split, i_cohesion and i_cas3: exploratory)

# Supplementary table -----

gene_cohesion %>%
  select(reference, sys_id, type, Geneid, defense_annotation, tu_id, tu_position, tu_n_genes, own_tu, cohesion, n_partners, least_cohesive) %>%
  arrange(reference, sys_id, desc(cohesion)) %>%
  write_tsv(paste0(tables_dir, "main-02i-defense-gene-cohesion.tsv"))

# All correlation options: median r per pair type (the panels show one) -----

pair_options %>%
  group_by(type, samples, method, adjustment) %>%
  summarize(n_pairs = n(), median_corr = median(corr), .groups = "drop") %>%
  mutate(type = factor(type, levels = names(pair_labels)), shown = samples == display_samples & method == pair_method & adjustment == pair_adjustment) %>%
  arrange(type, samples, method, adjustment) %>%
  write_tsv(paste0(tables_dir, "main-02fghi-correlation-options.tsv"))
