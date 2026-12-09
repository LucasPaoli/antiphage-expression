# The goal of this script is to redo the comparison of the same defense systems across strains (Figure 4a-d of the
# preprint, a supplementary figure of the revision; figure-homologs.R): is the expression of a defense system conserved
# when the same system is carried by another strain? For every pair of defense systems carried by two different strains,
# the correlation of their expression (a system: the median CLR of its genes, as from Figure 3) across the conditions
# both strains share, by relationship: similar systems (nucleotide identity above identity_similar), same subtype, same
# type, different types. Two examples (the preprint: PsyrTA of NILS44 and ECOR-46, conserved; CBASS I of NILS44 and
# NILS04, near-identical but not co-expressed) are drawn as condition means +/- SD of the replicate runs.
#
# Conditions across strains: the condition names carry the strain code (B{strain}-M{medium}-{phase}); a medium and
# phase is one condition across strains (00-utilities picardt_condition_key). Only condition means: the runs of two
# strains are not paired (the
# preprint paired them by replicate number, which is arbitrary). Every correlation option (correlation_methods, the
# adjustment_levels, raw and AT adjusted, each applied within the strain, before pooling); figure-homologs.R shows homolog_method and
# homolog_adjustment (Spearman, AT adjusted: as Figure 4).
#
# Inputs: Picard-T condition and run CLR (01-picardt-correlations.R), the curated defense genes (Google Sheet), GC content
# (03-compute-GC.py) and the nucleotide identity between defense systems (defense_identity_table: all pairs of system
# regions aligned, as for the preprint; columns defense_system_1, defense_system_2, identity in %).
#
# Output: 07-local-regulation/suppl-16-homologs.xlsx, one sheet per table, read by figure-homologs.R
#   homolog_pairs    : per option (method, adjustment) and pair of systems of two strains: r, number of shared conditions,
#                      types, subtypes, identity and relationship
#   homolog_examples : the two examples, condition means +/- SD of the runs (raw CLR), with the rho of the pair raw and AT
#                      adjusted (corr_label; raw: the points drawn)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

defense_identity_table = paste0(genome_dir, "ecoli-defenses-allpairs.out")   # nucleotide identity between defense systems (preprint)
homologs_file = paste0(tables_dir, "suppl-16-homologs.xlsx")    # output: one sheet per table

identity_similar = 90      # % nucleotide identity above which two systems are "similar systems" (as the preprint)
min_shared_conditions = 8  # pairs of strains sharing fewer conditions are left out
homolog_examples = list(   # c(system_1, system_2) or NULL: the similar systems with the highest / lowest r (shown option)
  conserved = c("NILS44-contig_1_PsyrTA_5", "ECOR-46-contig_2_PsyrTA_15"),       # the preprint, Figure 4c
  not_conserved = c("NILS44-contig_2_CBASS_I_11", "NILS04-contig_3_CBASS_I_12"))  # the preprint, Figure 4d
homolog_method = figure4_method           # the option of the examples' fallback, as figure-homologs.R (00-utilities)
homolog_adjustment = figure4_adjustment

relationship_levels = c(paste0("Similar systems (> ", identity_similar, "% identity)"), "Same subtype", "Same type", "Different types")

# Load input data -----

defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, defense_system, defense_type, defense_subtype, Geneid)
systems = defenses %>% distinct(reference, defense_system, defense_type, defense_subtype)
assertthat::assert_that(!any(duplicated(systems$defense_system)), msg = "Well, a defense system has two types or strains")
identity = read_tsv(defense_identity_table, col_names = c("defense_system_1", "defense_system_2", "identity"), show_col_types = FALSE) %>%
  filter(defense_system_1 != defense_system_2)
identity = bind_rows(identity, identity %>% rename(defense_system_1 = defense_system_2, defense_system_2 = defense_system_1)) %>%
  group_by(defense_system_1, defense_system_2) %>% summarize(identity = max(identity), .groups = "drop")   # both orientations
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T") %>% select(genome, Geneid, gc)
conditions = picardt_expression("conditions")
runs = picardt_expression("runs")
run_condition = runs %>% distinct(sample, condition) %>% deframe()
phase_of_key = conditions %>% distinct(key = picardt_condition_key(condition), phase) %>% distinct(key, .keep_all = TRUE) %>% deframe()
run_weights = runs %>% distinct(reference, sample, condition) %>% count(reference, condition, name = "n_runs")

message(sprintf("identity: %d system pairs, %d of the %d curated systems", nrow(identity) / 2,
                sum(systems$defense_system %in% identity$defense_system_1), nrow(systems)))

# System profiles, strain by strain, pooled by medium and phase -----

profiles_long = list()
for (s in sort(unique(conditions$reference))){
  mat = clr_matrix(conditions %>% filter(reference == s) %>% select(sample, Geneid, clr))
  strain_systems = defenses %>% filter(reference == s, Geneid %in% colnames(mat))
  groups = split(strain_systems$Geneid, strain_systems$defense_system)
  if (length(groups) == 0) next
  at = profiles(mat, list(at_rich_genes(gene_gc %>% filter(genome == s), colnames(mat), defenses$Geneid)))[, 1]
  for (adjustment in adjustment_levels){
    p = profiles(adjust_matrix(mat, adjustment, at), groups)
    rownames(p) = rownames(mat)
    profiles_long[[length(profiles_long) + 1]] = as_tibble(p, rownames = "condition") %>%
      pivot_longer(-condition, names_to = "defense_system", values_to = "value") %>%
      mutate(reference = s, adjustment = adjustment)
  }
}
pooled = bind_rows(profiles_long) %>%
  left_join(run_weights, by = c("reference", "condition")) %>%
  group_by(adjustment, defense_system, key = picardt_condition_key(condition)) %>%
  summarize(value = weighted.mean(value, coalesce(n_runs, 1L)), .groups = "drop")

# Correlations between the systems of two strains -----

homolog_pairs = list()
for (adjustment in adjustment_levels){
  wide = pooled %>% filter(adjustment == !!adjustment) %>% pivot_wider(id_cols = key, names_from = defense_system, values_from = value)
  m = as.matrix(wide %>% select(-key))
  shared = crossprod(!is.na(m))
  for (method in correlation_methods){
    r = suppressWarnings(cor(m, use = "pairwise.complete.obs", method = method))
    keep = upper.tri(r)
    homolog_pairs[[length(homolog_pairs) + 1]] = tibble(defense_system_1 = rownames(r)[row(r)[keep]], defense_system_2 = colnames(r)[col(r)[keep]],
                                                        corr = r[keep], n_conditions = shared[keep], method = method, adjustment = adjustment)
  }
}
homolog_pairs = bind_rows(homolog_pairs) %>%
  left_join(systems %>% rename_with(~ paste0(.x, "_1")), by = "defense_system_1") %>%
  left_join(systems %>% rename_with(~ paste0(.x, "_2")), by = "defense_system_2") %>%
  filter(reference_1 != reference_2, n_conditions >= min_shared_conditions) %>%
  left_join(identity, by = c("defense_system_1", "defense_system_2")) %>%
  mutate(relationship = case_when(!is.na(identity) & identity > identity_similar ~ relationship_levels[1],
                                  defense_subtype_1 == defense_subtype_2 ~ "Same subtype",
                                  defense_type_1 == defense_type_2 ~ "Same type",
                                  .default = "Different types"),
         samples = "conditions", .before = 1)

same_subtype = homolog_pairs %>% filter(method == method[1], adjustment == "raw", defense_subtype_1 == defense_subtype_2)
message(sprintf("same-subtype pairs with an identity: %d of %d", sum(!is.na(same_subtype$identity)), nrow(same_subtype)))
if (nrow(same_subtype) > 0 && mean(!is.na(same_subtype$identity)) < 0.5)
  warning("Fewer than half of the same-subtype pairs have an identity: do the system names of defense_identity_table match the defense Sheet?")
homolog_pairs %>% group_by(method, adjustment, relationship) %>%
  summarize(n_pairs = n(), median_r = round(median(corr, na.rm = TRUE), 2), .groups = "drop") %>% print(n = 40)

# Examples: condition means +/- SD of the runs (raw CLR, pooled by medium and phase) -----

shown = homolog_pairs %>% filter(method == homolog_method, adjustment == homolog_adjustment, relationship == relationship_levels[1])
pick_example = function(example, fallback){
  pair = if (is.null(example)) NULL else shown %>% filter((defense_system_1 == example[1] & defense_system_2 == example[2]) |
                                                            (defense_system_1 == example[2] & defense_system_2 == example[1]))
  if (!is.null(example) && nrow(pair) == 0) message("  example not found (", paste(example, collapse = ", "), "): the similar systems with the ", fallback, " r")
  if (is.null(pair) || nrow(pair) == 0) pair = if (fallback == "highest") shown %>% slice_max(corr, n = 1, with_ties = FALSE) else shown %>% slice_min(abs(corr), n = 1, with_ties = FALSE)
  pair
}
system_values = function(system){
  s = systems$reference[systems$defense_system == system]
  cond_mat = clr_matrix(conditions %>% filter(reference == s) %>% select(sample, Geneid, clr))
  run_mat = clr_matrix(runs %>% filter(reference == s) %>% select(sample, Geneid, clr))
  example_profile(cond_mat, run_mat, run_condition, defenses$Geneid[defenses$defense_system == system], key = picardt_condition_key)   # 00-utilities
}
homolog_example_values = map2_dfr(homolog_examples, c(conserved = "highest", not_conserved = "lowest")[names(homolog_examples)], function(example, fallback){
  pair = pick_example(example, fallback)
  if (nrow(pair) == 0) return(tibble())
  inner_join(system_values(pair$defense_system_1) %>% select(condition, x = value, x_sd = sd),
             system_values(pair$defense_system_2) %>% select(condition, y = value, y_sd = sd), by = "condition") %>%
    mutate(phase = unname(phase_of_key[condition]), defense_system_1 = pair$defense_system_1, defense_system_2 = pair$defense_system_2,
           identity = pair$identity,
           corr_label = homolog_pairs %>%   # rho of the pair for each adjustment (raw: the points drawn)
             filter(method == homolog_method, ((defense_system_1 == pair$defense_system_1 & defense_system_2 == pair$defense_system_2) |
                                               (defense_system_1 == pair$defense_system_2 & defense_system_2 == pair$defense_system_1))) %>%
             mutate(adjustment = factor(adjustment, levels = adjustment_levels)) %>% arrange(adjustment) %>%
             with(paste(sprintf("%s %.2f", adjustment_short[as.character(adjustment)], corr), collapse = ", ")))
}, .id = "example")
homolog_example_values %>% distinct(example, defense_system_1, defense_system_2, identity, corr_label) %>% print()

# Write the tables -----

tables = list(homolog_pairs = homolog_pairs, homolog_examples = homolog_example_values)
map_int(tables, nrow)
dir.create(dirname(homologs_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, homologs_file)   # 00-utilities: tables of 1M+ rows as tsv.gz
