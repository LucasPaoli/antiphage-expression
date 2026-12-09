# The goal of this script is to check the correlations of the NILS08 CBASS genes behind Figure 2i (JAB anti-correlated
# with the rest of the TU, r -0.5 to -0.8) against the earlier versions: Figure 2j of the paper (Pearson, runs: JAB
# 0.04, 0.15, -0.33 with SAVED, Cyclase, ThiF) and the earlier reviewer pairs plot (Spearman, 35 curated runs: JAB
# +0.15 to +0.38). It computes, for the same five genes:
#   1. Pearson, condition means (replicate runs averaged), raw               -> Figure 2i of the revision
#   2. Spearman, condition means, raw                                         -> 03-suppl-figure-3b-cbass-pairs.R (current)
#   3. Pearson, runs                                                          -> Figure 2j of the paper
#   4. Spearman, runs                                                         -> the earlier reviewer pairs plot
#   5. Pearson, runs, within condition (each run minus its condition mean): the replicate-to-replicate covariation
#   7. the pair table of 02-transcriptional-units/05 (same genes), as a cross-check of the code path of Figure 2f-h
# A run-level correlation mixes the covariation between conditions (biology) with the covariation between replicates
# of a condition (technical, e.g. coverage shared by neighbouring genes). If 5 is positive while 1 is negative, the
# earlier positive values came from the replicates, and averaging them (as all revised co-expression) reveals the
# opposite response of JAB across conditions; if 3-4 do not reproduce the earlier values, check the gene ids.
# and plots each gene's CLR per condition (centred), to see what drives the JAB correlations (growth phase, medium).
#
# Output: 02-transcriptional-units/cbass-locus/check-cbass-correlations.pdf, and the tables printed

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

transcripto_table = picardt_runs_table   # runs (paper)
pair_correlations_table = paste0(tables_dir, "E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz")   # 05

strain = "NILS08"
cbass_dict = c("NILS08-contig_1_3361" = "HNH", "NILS08-contig_1_3362" = "SAVED", "NILS08-contig_1_3363" = "Cyclase",
               "NILS08-contig_1_3364" = "ThiF", "NILS08-contig_1_3365" = "JAB")   # as 03-suppl-figure-3b-cbass-pairs.R

pairs_long = function(m, version){
  # correlation matrix -> one row per gene pair (upper triangle), genes in locus order
  as_tibble(m, rownames = "gene1") %>%
    pivot_longer(-gene1, names_to = "gene2", values_to = "r") %>%
    filter(match(gene1, cbass_dict) < match(gene2, cbass_dict)) %>%
    mutate(version = version)
}

# Load input data -----

conditions = read_tsv(condition_clr_table, show_col_types = FALSE) %>%
  filter(reference == strain, Geneid %in% names(cbass_dict)) %>%
  mutate(gene = cbass_dict[Geneid])
curation = read_curated(ss = suppl_table_2_ss, sheet = "Pangenome-based curation") %>%
  select(run_accession, reference = cluster_strain, qc_level)
runs = read_tsv(transcripto_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE) %>%
  filter(reference == strain, Geneid %in% names(cbass_dict)) %>%
  inner_join(curation %>% filter(qc_level %in% c("good", "okay")), by = c("reference", "run_accession")) %>%
  mutate(gene = cbass_dict[Geneid])

# Sanity checks
assertthat::assert_that(n_distinct(conditions$gene) == 5, n_distinct(runs$gene) == 5, msg = "Well, some CBASS genes are missing")
conditions %>% count(phase, name = "n_gene_conditions")
runs %>% distinct(run_accession) %>% nrow()   # 35 in the earlier reviewer pairs plot

# Correlations -----

wide = function(x, value, sample) x %>% select(sample = all_of(sample), gene, value = all_of(value)) %>%
  pivot_wider(names_from = gene, values_from = value) %>% select(-sample) %>% select(all_of(unname(cbass_dict))) %>% as.matrix()

runs = runs %>%
  mutate(condition = picardt_condition(run_accession, strain)) %>%   # B{strain}-M{medium}-{phase}, as 01-picardt-correlations.R
  group_by(gene, condition) %>% mutate(within = clr - mean(clr)) %>% ungroup()

versions = bind_rows(
  pairs_long(cor(wide(conditions, "clr", "condition")), "1. Pearson, conditions (Fig. 2i)"),
  pairs_long(cor(wide(conditions, "clr", "condition"), method = "spearman"), "2. Spearman, conditions"),
  pairs_long(cor(wide(runs, "clr", "run_accession")), "3. Pearson, runs (paper)"),
  pairs_long(cor(wide(runs, "clr", "run_accession"), method = "spearman"), "4. Spearman, runs (earlier R1)"),
  pairs_long(cor(wide(runs, "within", "run_accession")), "5. Pearson, within condition"))

pair_table = read_tsv(pair_correlations_table, show_col_types = FALSE) %>%
  filter(reference == strain, Gene1 %in% names(cbass_dict), Gene2 %in% names(cbass_dict),
         samples == "conditions", method == "pearson", adjustment == "raw") %>%   # 05 has every option: version 1 here
  transmute(gene1 = cbass_dict[Gene1], gene2 = cbass_dict[Gene2], r = corr, version = "7. pair table (05)") %>%
  mutate(swap = match(gene1, cbass_dict) > match(gene2, cbass_dict), g1 = ifelse(swap, gene2, gene1), g2 = ifelse(swap, gene1, gene2)) %>%
  transmute(gene1 = g1, gene2 = g2, r, version)

# Influence of single conditions on the Pearson correlations of condition means: leave one condition out (ThiF-JAB)
loo = map_dbl(set_names(unique(conditions$condition)), ~ cor(wide(conditions %>% filter(condition != .x), "clr", "condition"))["ThiF", "JAB"])
round(sort(loo), 2)
# share of each gene's variance across conditions carried by each condition (NILS08, all CBASS genes): 1/n expected
conditions %>% group_by(gene) %>% mutate(share = (clr - mean(clr))^2 / sum((clr - mean(clr))^2)) %>% ungroup() %>%
  select(condition, gene, share) %>% pivot_wider(names_from = gene, values_from = share) %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>% print(n = 20)
# runs of each condition (discordant replicates inflate a condition mean)
runs %>% select(run_accession, gene, clr) %>% pivot_wider(names_from = gene, values_from = clr) %>% arrange(run_accession) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2))) %>% print(n = 50)

bind_rows(versions, pair_table) %>%
  mutate(pair = paste(gene1, gene2, sep = "-"), r = round(r, 2)) %>%
  select(pair, version, r) %>%
  pivot_wider(names_from = version, values_from = r) %>%
  print(width = 250)

# What drives the JAB correlations: CLR per condition, each gene centred on its mean -----

conditions %>%
  group_by(gene) %>% mutate(centred = clr - mean(clr)) %>% ungroup() %>%
  mutate(gene = factor(gene, levels = cbass_dict), medium = unname(medium_dict[str_split_i(condition, "-", 2)]),
         condition = fct_reorder(condition, as.integer(factor(phase)))) %>%
  ggplot(aes(x = condition, y = centred, colour = gene, group = gene)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.2) +
  geom_line(linewidth = 0.4) +
  geom_point(size = 0.8) +
  facet_grid(~ phase, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = function(x) unname(medium_dict[str_split_i(x, "-", 2)])) +   # the medium
  labs(x = NULL, y = "CLR, centred on the gene's mean", colour = NULL, title = paste0("CBASS, ", strain, ": condition means")) +
  theme_minimal() +
  theme(text = element_text(size = 6), axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())

ggsave(paste0(qc_dir, "check-cbass-correlations.pdf"), height = 60, width = 120, unit = "mm")
