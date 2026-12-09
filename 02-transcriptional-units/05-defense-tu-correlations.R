# The goal of this script is to compute the expression correlations behind the TU-resolved Figure 2h-i and the island
# supplementary panel: correlation of CLR values across the samples of each strain, for the following gene pairs, with
# every option (00-utilities, correlation options): Pearson and Spearman, across conditions (replicate runs averaged)
# and across runs (as the preprint), raw. The figures show one (06, 07: pearson, raw, display_samples): Figure 2
# describes co-expression as observed, growth-phase regulation included (shared with many other genes, as the
# random-pair background shows); what growth phase and the AT-rich layer explain is the subject of Figure 3.
#   - defense system pairs (multi-gene systems), by TU relationship:
#       Same TU / Different TU, same strand / Opposite strands
#   - genome background:
#       Same TU (genome)                       all pairs of genes within each multi-gene TU
#       Adjacent, across TU boundary (genome)  last gene of a TU and first gene of the next TU on the same strand
#   - defense islands, each defense gene against the other genes of its island:
#       Defense - defense, other system / Defense - embedded, same TU / Defense - embedded, other TU / Defense - flanking
#   - references of the original Figure 2h: Different defense systems (same strain), Random gene pairs (300 per strain),
#     Co-localized genes (non-defense gene pairs at the same distance along the contig as the pairs of a defense system)
#
# Output: E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz, one row per gene pair and option (reference, group, Gene1, Gene2,
# type, samples, method, adjustment, corr, n_samples), read by 06-figure-2hi-defense-tu-correlations.R and
# 07-suppl-figure-2ab-defense-tus.R

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

results_dir = tu_results_dir   # 00-utilities: the server steps' results (NAS)
tus_table = paste0(results_dir, "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")   # 01-run-opdetect.py
pair_adjustments = c("raw")   # with each of correlation_methods and sample_kinds (00-utilities)
defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")   # written by 04-defense-tu-tables.R

output_file = paste0(tables_dir, "E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz")

n_random_pairs = 300   # random gene pairs per strain, as in Figure 2h
set.seed(1)

all_pairs = function(genes) {
  # every unordered pair of a vector of genes, as a two-column tibble
  if (length(genes) < 2) return(tibble(Gene1 = character(), Gene2 = character()))
  as_tibble(t(combn(genes, 2)), .name_repair = ~ c("Gene1", "Gene2"))
}

# Load input data -----

condition_clr = read_tsv(condition_clr_table, show_col_types = FALSE) %>%
  filter(in_correlations) %>%   # genes kept in the correlations (no missing value, non-zero variance across conditions)
  select(reference, condition, Geneid)
expression = map(set_names(sample_kinds), picardt_expression)   # 00-utilities: conditions and runs
tus = read_tsv(tus_table, show_col_types = FALSE) %>% mutate(genes = str_split(genes, ","))
systems = readxl::read_excel(defense_tus_file, sheet = "systems")
defense_genes = readxl::read_excel(defense_tus_file, sheet = "genes") %>% filter(as.logical(defense_gene))
island_genes = readxl::read_excel(defense_tus_file, sheet = "island_genes")

# Gene pairs -----

# Defense system pairs (multi-gene systems, all genes on the TU map)
analysed = systems %>% filter(as.logical(multi_gene), tu_structure != "not on TU map")
system_pairs = defense_genes %>%
  filter(sys_id %in% analysed$sys_id) %>%
  group_by(reference, group = sys_id) %>%
  reframe(all_pairs(Geneid)) %>%
  left_join(defense_genes %>% select(Gene1 = Geneid, tu1 = tu_id, strand1 = Strand), by = "Gene1") %>%
  left_join(defense_genes %>% select(Gene2 = Geneid, tu2 = tu_id, strand2 = Strand), by = "Gene2") %>%
  mutate(type = case_when(tu1 == tu2 ~ "Same TU", strand1 == strand2 ~ "Different TU, same strand", .default = "Opposite strands")) %>%
  select(reference, group, Gene1, Gene2, type)

# Genome background: pairs within multi-gene TUs, and adjacent pairs across same-strand TU boundaries (genes are listed
# in transcription order: the right end of a + TU is its last gene, of a - TU its first gene)
same_tu_pairs = tus %>%
  filter(n_genes > 1) %>%
  group_by(reference, group = tu_id) %>%
  reframe(all_pairs(genes[[1]])) %>%
  mutate(type = "Same TU (genome)")
adjacent_pairs = tus %>%
  arrange(reference, Chr, Start) %>%
  group_by(reference, Chr) %>%
  mutate(next_strand = lead(Strand), next_genes = lead(genes)) %>%
  ungroup() %>%
  filter(!is.na(next_strand), Strand == next_strand) %>%
  mutate(Gene1 = map2_chr(genes, Strand, ~ if (.y == "+") last(.x) else first(.x)),
         Gene2 = map2_chr(next_genes, next_strand, ~ if (.y == "+") first(.x) else last(.x)),
         type = "Adjacent, across TU boundary (genome)") %>%
  select(reference, group = tu_id, Gene1, Gene2, type)

# Island pairs: each defense gene against the other genes of its island (defense pairs of different systems once)
island_pairs = island_genes %>%
  select(reference, group = island_name, Gene1 = Geneid, type1 = gene_type, sys1 = defense_system, tu1 = tu_id) %>%
  filter(type1 == "defense") %>%
  inner_join(island_genes %>% select(group = island_name, Gene2 = Geneid, type2 = gene_type, sys2 = defense_system, tu2 = tu_id),
             by = "group", relationship = "many-to-many") %>%
  filter(Gene1 != Gene2, !(type2 == "defense" & ((sys1 == sys2) %in% TRUE | Gene1 > Gene2))) %>%
  mutate(type = case_when(type2 == "defense" ~ "Defense - defense, other system",
                          type2 == "embedded" & (tu1 == tu2) %in% TRUE ~ "Defense - embedded, same TU",
                          type2 == "embedded" ~ "Defense - embedded, other TU",
                          .default = "Defense - flanking")) %>%
  select(reference, group, Gene1, Gene2, type)

# References of the original Figure 2h: defense genes of different systems, and random gene pairs
reference_pairs = defense_genes %>%
  group_by(reference) %>%
  reframe(all_pairs(Geneid)) %>%
  filter(defense_genes$sys_id[match(Gene1, defense_genes$Geneid)] != defense_genes$sys_id[match(Gene2, defense_genes$Geneid)]) %>%
  mutate(group = NA_character_, type = "Different defense systems")
random_pairs = condition_clr %>%
  distinct(reference, Geneid) %>%
  filter(reference %in% defense_genes$reference) %>%
  group_by(reference) %>%
  reframe(g = map(seq_len(n_random_pairs), ~ sample(Geneid, 2)), Gene1 = map_chr(g, 1), Gene2 = map_chr(g, 2)) %>%
  transmute(reference, group = NA_character_, Gene1, Gene2, type = "Random gene pairs")

# Co-localized genes (control of the original Figure 2h, now distance-matched): for each pair of genes of a defense
# system, a pair of non-defense genes of the same strain and contig at the same distance (in genes along the contig)
gene_order = tus %>%
  select(reference, Chr, Start, Strand, genes) %>%
  mutate(genes = map2(genes, Strand, ~ if (.y == "-") rev(.x) else .x)) %>%   # genes in genomic order (listed in transcription order)
  arrange(reference, Chr, Start) %>%
  unnest_longer(genes, values_to = "Geneid") %>%
  group_by(reference, Chr) %>% mutate(idx = row_number()) %>% ungroup() %>%
  select(reference, Chr, idx, Geneid)
system_distances = system_pairs %>%
  left_join(gene_order %>% select(Gene1 = Geneid, chr1 = Chr, idx1 = idx), by = "Gene1") %>%
  left_join(gene_order %>% select(Gene2 = Geneid, chr2 = Chr, idx2 = idx), by = "Gene2") %>%
  filter(chr1 == chr2) %>%
  count(reference, d = abs(idx2 - idx1), name = "n_pairs")
non_defense = gene_order %>% filter(!Geneid %in% defense_genes$Geneid, Geneid %in% condition_clr$Geneid)
colocalized_pairs = pmap_dfr(system_distances, function(reference, d, n_pairs){
  g = non_defense[non_defense$reference == reference, ]
  candidates = g %>% inner_join(g %>% transmute(Chr, idx = idx - d, Gene2 = Geneid), by = c("Chr", "idx"))
  if (nrow(candidates) == 0) return(NULL)
  candidates[sample(nrow(candidates), n_pairs, replace = nrow(candidates) < n_pairs), ] %>%
    transmute(reference, group = NA_character_, Gene1 = Geneid, Gene2, type = "Co-localized genes")
})
system_distances %>% group_by(d) %>% summarize(n_pairs = sum(n_pairs)) %>% print(n = 15)   # distance distribution matched

pairs = bind_rows(system_pairs, same_tu_pairs, adjacent_pairs, island_pairs, reference_pairs, random_pairs, colocalized_pairs)
pairs %>% count(type)

# Correlations, strain by strain, for every option -----
# The same pairs for every option: genes kept across conditions (and with a value in every run of the strain)

pair_corr = function(mat, pairs){
  # r of each pair from the column-standardised matrix (Pearson; Spearman on ranked columns)
  z = scale(mat)
  colSums(z[, pairs$Gene1, drop = FALSE] * z[, pairs$Gene2, drop = FALSE]) / (nrow(z) - 1)
}

results = tibble()
for (s in sort(unique(pairs$reference))){
  kept = condition_clr$Geneid[condition_clr$reference == s]
  mats = map(expression, ~ clr_matrix(.x %>% filter(reference == s, Geneid %in% kept)))   # 00-utilities
  genes = reduce(map(mats, colnames), intersect)
  strain_pairs = pairs %>% filter(reference == s, Gene1 %in% genes, Gene2 %in% genes)   # genes left out: missing or constant
  for (samples in sample_kinds){
    mat = mats[[samples]][, genes, drop = FALSE]
    for (adjustment in pair_adjustments){
      adjusted = adjust_matrix(mat, adjustment)   # 00-utilities (raw)
      for (method in correlation_methods){
        m = if (method == "spearman") apply(adjusted, 2, rank) else adjusted
        results = bind_rows(results, strain_pairs %>% mutate(samples = samples, method = method, adjustment = adjustment,
                                                             corr = pair_corr(m, strain_pairs), n_samples = nrow(m)))
      }
    }
  }
  message(sprintf("  %s: %d conditions, %d runs, %d pairs", s, nrow(mats$conditions), nrow(mats$runs), nrow(strain_pairs)))
}

results %>% group_by(type, samples, method, adjustment) %>% summarize(n = n(), median_corr = round(median(corr), 3), .groups = "drop") %>%
  pivot_wider(names_from = c(samples, method, adjustment), values_from = median_corr, names_sep = " / ") %>% print(n = 30, width = 250)

# Write the table -----

dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
results %>% write_tsv(output_file)
