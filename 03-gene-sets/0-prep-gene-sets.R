# The goal of this script is to look, without a prior marker choice, for gene sets whose expression follows defense
# systems, in both datasets independently (follow-up of Figure 3j-m and of the SOS analysis, Reviewer 1, 2a). The SOS
# association of Figure 3m does not hold in the SOS induction experiment nor in the iModulons compendia, so every
# regulatory module of each organism is tested the same way, and the recurrent ones are reported.
#
# Gene sets are the iModulons (independently modulated gene sets; Sastry et al. 2019, Nat Commun 10:5536):
#   - iModulons compendia: the iModulons of each compendium (membership used in the paper), named from the iModulonDB
#     iM_table.csv of the same dataset (k = iModulon k of the membership, checked on the iModulon sizes)
#   - Picard-T: the E. coli K-12 iModulons, transferred to each strain by gene name (names unique in the strain)
#   - both: GC content deciles of the non-defense genes (decile 1 = AT-rich genes, the class silenced by H-NS and its
#     paralogs; Navarre et al. 2006, Science 313:236; Lucchini et al. 2006, PLoS Pathog 2:e81), since defense systems
#     are horizontally acquired and the strongest gene-level correlations involve such genes
#
# Design, as Figure 3j-m: a defense system is the median CLR of its genes, a gene set is the median CLR of its
# non-defense members (at least 3 genes), Pearson correlation across the samples of a compendium or the conditions of a
# strain (Picard-T: replicate runs averaged, 01-picardt-correlations.R), and the percentile of |r| among the |r| of the
# gene set with all other non-defense genes (50 = like any gene), and with the non-defense genes of the same expression
# decile as the system only (defense genes are lowly expressed, and lowly expressed genes share part of their
# variation). Since the AT-rich genes turn out to be the main axis, every association
# is also given as a partial correlation given the AT-rich gene profile (GC decile 1), to separate gene sets that follow
# defense systems on their own from proxies of that axis. Every correlation is computed with each of correlation_methods
# and, in Picard-T, each kind of sample (00-utilities: conditions and runs; columns samples and method); the figures show
# one (shown_option: display_samples, vignette_method).
#
# Output: 03-gene-sets/GENE-SETS.xlsx, one sheet per table, read by figure-gene-sets.R, figure-sigma-factors.R,
# figure-salt-vignettes.R and 0-prep-sigma-factors.R
#   genesets        : gene sets per genome (name, category, function, size, defense genes removed)
#   system_sets     : defense system x gene set correlations (raw and AT adjusted), with the percentile among all
#                     non-defense genes and among expression-matched genes
#   system_gc       : defense systems (type), GC content (median of their genes) and its percentile in the genome
#   at_condition_r2 : Picard-T runs, share of the variance of the AT-rich profile explained by the condition (medium x
#                     phase), against genes and defense systems (a technical GC bias varies between libraries, so it would
#                     leave replicates of a condition apart; Benjamini & Speed 2012, Nucleic Acids Res 40:e72)
#   hns_targets     : Picard-T, mean correlation (raw) of each defense system with AT-rich RegulonDB H-NS
#                     targets, other AT-rich genes, and other H-NS targets
#   top_genes       : for each defense system, the 10 non-defense genes with the highest |r| (with product)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

# Picard-T
transcripto_table = picardt_runs_table   # runs (at_condition_r2 only)
curation = read_curated(ss = suppl_table_2_ss, sheet = "Pangenome-based curation") %>%
  select(run_accession, genome = cluster_strain, qc_level)
qc_levels = c("good", "okay")   # as in the main analyses
regulondb_tus = regulondb_table   # RegulonDB 13.5 (H-NS targets of K-12), resolved in 00-utilities: the deposit holds
                                  # it under external/, this machine under transcriptomics/

# Shared inputs (01-data-preprocessing)

# iModulons

genesets_file = paste0(tables_dir, "GENE-SETS.xlsx")   # output: one sheet per table

min_set_size = 3   # non-defense members with expression data
n_top_genes = 10
n_expression_bins = 10   # expression-matched background: genes of the same median CLR decile as the system


condition_r2 = function(y, conditions) {
  # Share of the variance of a profile explained by the condition of the runs (one-way ANOVA R2)
  means = ave(y, conditions)
  sum((means - mean(y))^2) / sum((y - mean(y))^2)
}

correlate = function(mat, systems, sets, defense_ids, method = "pearson"){
  # Defense system x gene set correlations, with the percentile of |r| among the |r| of the gene set with the other
  # non-defense genes: all of them, and those of the same expression decile as the system (median CLR); and the top
  # non-defense genes of each system. Adjustments: raw; AT adjusted (partial correlation given the AT-rich profile, set
  # "-1"). mat: samples x genes; systems and sets:
  # named lists of genes (sets: non-defense members)
  sys_prof = profiles(mat, systems)
  set_prof = profiles(mat, sets)
  background = mat[, !colnames(mat) %in% defense_ids, drop = FALSE]
  bg_level = row_medians(t(background))   # median of each gene (00-utilities)
  edges = quantile(bg_level, seq(0, 1, length.out = n_expression_bins + 1)[2:n_expression_bins])
  bg_bin = findInterval(bg_level, edges)
  sys_bin = setNames(findInterval(apply(sys_prof, 2, median), edges), colnames(sys_prof))
  is_member = sapply(sets, function(s) colnames(background) %in% s)   # members are not background

  adjustments = list("raw" = FALSE, "AT adjusted" = TRUE)
  rows = list(); top = list()
  for (adjustment in names(adjustments)){
    by_at = adjustments[[adjustment]]
    at = set_prof[, "-1"]
    tr = function(m) if (by_at) residualise(m, at) else m
    keep_sets = if (by_at) setdiff(names(sets), "-1") else names(sets)   # the AT-rich profile is constant once adjusted for itself
    s_prof = tr(sys_prof); p_prof = tr(set_prof[, keep_sets, drop = FALSE]); g_prof = tr(background)
    if (method == "spearman") { s_prof = rank_columns(s_prof); p_prof = rank_columns(p_prof); g_prof = rank_columns(g_prof) }   # ranked once
    r_sys_set = cor(s_prof, p_prof)              # systems x sets (Pearson, on ranks for Spearman)
    r_gene_set = abs(cor(g_prof, p_prof))        # background genes x sets
    # percentile of each system's |r| among the |r| of the set with the non-member background genes: all of them, and
    # those of the system's expression decile (00-utilities percentile_of, the share strictly below)
    abs_sys = abs(r_sys_set)
    rows[[length(rows) + 1]] = map_dfr(keep_sets, function(p) tibble(
      defense_system = rownames(abs_sys), set_id = as.integer(p), adjustment = adjustment, corr = r_sys_set[, p],
      background_percentile = percentile_of(abs_sys[, p], r_gene_set[!is_member[, p], p]),
      matched_percentile = map2_dbl(abs_sys[, p], sys_bin[rownames(abs_sys)], function(r, b)
        if (is.na(b)) NA_real_ else percentile_of(r, r_gene_set[!is_member[, p] & bg_bin == b, p]))))
    if (!by_at){
      r_sys_gene = cor(s_prof, g_prof)           # systems x background genes
      top[[length(top) + 1]] = as_tibble(r_sys_gene, rownames = "defense_system") %>%
        pivot_longer(-defense_system, names_to = "Geneid", values_to = "corr") %>%
        slice_max(abs(corr), n = n_top_genes, by = defense_system, with_ties = FALSE) %>%
        mutate(adjustment = adjustment, .after = defense_system)
    }
  }
  list(rows = bind_rows(rows), top = bind_rows(top))
}

# iModulon names -----

membership = read_tsv(membership_table, show_col_types = FALSE) %>% transmute(reference, set_id = as.integer(iModulon), Geneid = Geneim)
sizes = membership %>% count(reference, set_id)

# iModulonDB tables of the datasets used in the paper ({dataset}/iM_table.csv, k = iModulon k of the membership)
labels = map_dfr(intersect(names(imodulons_dataset_dict), unique(membership$reference)), function(ref){
  table = read_csv(paste0(data_dir, imodulons_dataset_dict[ref], "/iM_table.csv"), show_col_types = FALSE, guess_max = 10000)
  check = table %>% select(set_id = k, n_genes) %>% inner_join(sizes %>% filter(reference == ref), by = "set_id")
  agreement = mean(check$n_genes == check$n)
  # every iModulon of the membership must be in the table (the table can have more, e.g. iModulons without members)
  assertthat::assert_that(nrow(check) == sum(sizes$reference == ref), agreement >= 0.95, msg = sprintf("%s: iM_table.csv does not match the membership (%.2f)", ref, agreement))
  message(sprintf("  %s: %d of %d iModulons in the membership, size agreement %.3f", ref, nrow(check), nrow(table), agreement))
  table %>% transmute(reference = ref, set_id = as.integer(k), set_name = as.character(name), category = as.character(category), `function` = as.character(`function`))
})

# Load input data -----

# H-NS targets of K-12: genes of the transcription units regulated by H-NS (RegulonDB)
regulondb = read_tsv(regulondb_tus, comment = "#", col_types = cols(.default = "c")) %>%
  rename_with(~ str_remove(str_trim(.x), "^[0-9]+\\)"))   # header "1)tuId  2)tuName ...": tuGenesNames, sigmaFactor, tfsNames, tuGenesBnumber
hns_targets = regulondb %>% filter(map_lgl(str_split(tfsNames, ","), ~ "H-NS" %in% .x)) %>% pull(tuGenesNames) %>% str_split(";") %>% unlist() %>% str_trim() %>% unique()
message(sprintf("%d H-NS target genes (RegulonDB)", length(hns_targets)))

gff = read_tsv(gff_table, show_col_types = FALSE) %>% filter(!is.na(im_gene_id))
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE)

vignette_inputs = load_vignette_inputs()   # 00-utilities: Picard-T conditions and runs, iModulons samples / conditions x centrings

defense = bind_rows(
  read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>% transmute(dataset = "Picard-T", genome = reference, Geneid, defense_system, defense_type),
  read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
    transmute(dataset = "iModulons", genome = reference, Geneid = imodulons_gene_Id, defense_system, defense_type)) %>%
  distinct()

# Gene sets per genome: compendium iModulons, the K-12 iModulons transferred by gene name to the Picard-T strains, and
# the GC deciles of the non-defense genes
products = bind_rows(gff %>% transmute(dataset = "iModulons", genome = reference, Geneid = im_gene_id, gene_name, product = gene_product),
                     gene_gc %>% filter(dataset == "Picard-T") %>% select(dataset, genome, Geneid, gene_name, product)) %>%
  distinct(dataset, genome, Geneid, .keep_all = TRUE)
k12_sets = membership %>% filter(reference == "ecoli") %>%
  inner_join(gff %>% filter(reference == "ecoli") %>% select(Geneid = im_gene_id, gene_name), by = "Geneid") %>%
  filter(!is.na(gene_name)) %>% distinct(set_id, gene_name)
unique_names = products %>% filter(dataset == "Picard-T", !is.na(gene_name)) %>% group_by(genome, gene_name) %>% filter(n() == 1) %>% ungroup()
gc_sets = gene_gc %>%
  anti_join(defense, by = c("dataset", "genome", "Geneid")) %>%
  group_by(dataset, genome) %>%
  mutate(set_id = -as.integer(gc_decile(gc, gc))) %>%   # 00-utilities: decile among the non-defense genes (1 = AT-rich)
  ungroup()
genesets = bind_rows(
  membership %>% transmute(dataset = "iModulons", genome = reference, set_id, Geneid),
  k12_sets %>% inner_join(unique_names, by = "gene_name", relationship = "many-to-many") %>% transmute(dataset, genome, set_id, Geneid),
  gc_sets %>% select(dataset, genome, set_id, Geneid)) %>%
  distinct()

# Correlations, genome by genome -----

system_sets = list(); top_genes = list(); set_table = list(); hns_rows = list()
done = character()
for (key in vignette_inputs$keys %>% transpose()){
  mat = vignette_inputs$matrix(key)
  genome_defense = defense %>% filter(dataset == key$dataset, genome == key$genome, Geneid %in% colnames(mat))
  if (nrow(genome_defense) == 0) next
  systems = split(genome_defense$Geneid, genome_defense$defense_system)
  genome_sets = genesets %>% filter(dataset == key$dataset, genome == key$genome, Geneid %in% colnames(mat))
  members = split(genome_sets$Geneid, genome_sets$set_id) %>% map(~ setdiff(.x, genome_defense$Geneid))
  removed = lengths(split(genome_sets$Geneid, genome_sets$set_id)) - lengths(members)
  sets = members[lengths(members) >= min_set_size]

  for (method in vignette_methods){
    out = correlate(mat, systems, sets, genome_defense$Geneid, method)
    system_sets[[length(system_sets) + 1]] = out$rows %>% mutate(dataset = key$dataset, genome = key$genome, samples = key$samples, centring = key$centring, method = method)
    top_genes[[length(top_genes) + 1]] = out$top %>% mutate(dataset = key$dataset, genome = key$genome, samples = key$samples, centring = key$centring, method = method)
  }
  if (!paste(key$dataset, key$genome) %in% done)   # once per genome
    set_table[[length(set_table) + 1]] = tibble(dataset = key$dataset, genome = key$genome, set_id = as.integer(names(sets)),
                                                n_genes = lengths(sets), n_defense_genes_removed = removed[names(sets)])
  done = c(done, paste(key$dataset, key$genome))
  message(sprintf("  %s %s (%s, %s): %d samples, %d defense systems, %d gene sets", key$dataset, key$genome, key$samples, key$centring, nrow(mat), length(systems), length(sets)))

  if (key$dataset == "Picard-T"){
    # Are the AT-rich genes that follow defense systems the curated H-NS targets of K-12? (raw)
    targets = unique_names %>% filter(genome == key$genome, gene_name %in% hns_targets) %>% pull(Geneid)
    at_genes = c(sets[["-1"]], sets[["-2"]])   # GC deciles 1-2
    groups = list("AT-rich, H-NS target" = intersect(at_genes, targets), "AT-rich, other" = setdiff(at_genes, targets),
                  "other, H-NS target" = setdiff(intersect(targets, colnames(mat)), c(genome_defense$Geneid, at_genes)))
    for (method in vignette_methods){
      r = cor(profiles(mat, systems), mat, method = method)   # systems x genes
      hns_rows[[length(hns_rows) + 1]] = imap_dfr(groups[lengths(groups) > 0], function(g, group)
        tibble(genome = key$genome, samples = key$samples, method = method, defense_system = rownames(r), gene_group = group, n_genes = length(g),
               mean_corr = rowMeans(r[, g, drop = FALSE])))
    }
  }
}

# Is the AT-rich profile reproducible between replicates? Share of its variance explained by the condition (medium x
# phase), against the same share for each non-defense gene and each defense system (Picard-T runs, not conditions)
runs = read_tsv(transcripto_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE) %>%
  rename(genome = reference) %>%
  inner_join(curation %>% filter(qc_level %in% qc_levels) %>% select(-qc_level), by = c("genome", "run_accession"))
at_r2 = map_dfr(sort(unique(runs$genome)), function(g){
  mat = clr_matrix(runs %>% filter(genome == g) %>% rename(sample = run_accession))
  conditions = str_replace(rownames(mat), "^[^-]+-([^-]+)-[^-]+-([^-]+)$", "\\1-\\2")
  g_defense = defense %>% filter(dataset == "Picard-T", genome == g, Geneid %in% colnames(mat))
  g_sets = gc_sets %>% filter(dataset == "Picard-T", genome == g, Geneid %in% colnames(mat))
  if (nrow(g_defense) == 0) return(tibble())
  tibble(genome = g, n_runs = nrow(mat), n_conditions = n_distinct(conditions),
         r2_gc_decile_1 = condition_r2(profiles(mat, list(g_sets$Geneid[g_sets$set_id == -1]))[, 1], conditions),
         r2_gc_decile_10 = condition_r2(profiles(mat, list(g_sets$Geneid[g_sets$set_id == -n_gc_bins]))[, 1], conditions),
         median_r2_genes = median(apply(mat[, !colnames(mat) %in% g_defense$Geneid], 2, condition_r2, conditions)),
         median_r2_defense_systems = median(apply(profiles(mat, split(g_defense$Geneid, g_defense$defense_system)), 2, condition_r2, conditions)))
})

# Tables -----

set_table = bind_rows(set_table) %>%
  mutate(reference = ifelse(dataset == "Picard-T", "ecoli", genome)) %>%
  left_join(labels, by = c("reference", "set_id")) %>%
  mutate(set_name = case_when(set_id < 0 ~ paste("GC decile", -set_id), is.na(set_name) ~ paste("iModulon", set_id), .default = set_name),
         category = ifelse(set_id < 0, "GC content", category)) %>%
  select(-reference) %>%
  arrange(dataset, genome, set_id)
system_types = defense %>% distinct(dataset, genome, defense_system, defense_type)
system_sets = bind_rows(system_sets) %>%
  select(dataset, genome, samples, centring, method, defense_system, set_id, adjustment, corr, background_percentile, matched_percentile) %>%
  mutate(across(c(corr, background_percentile, matched_percentile), ~ round(.x, 4))) %>%   # ~110,000 rows: names are in genesets and system_gc
  arrange(dataset, genome, samples, centring, method, defense_system, set_id, adjustment)
top_genes = bind_rows(top_genes) %>%
  left_join(system_types, by = c("dataset", "genome", "defense_system")) %>%
  left_join(products, by = c("dataset", "genome", "Geneid")) %>%
  select(dataset, genome, samples, centring, method, defense_system, adjustment, Geneid, corr, defense_type, gene_name, product)
system_gc = defense %>%
  semi_join(set_table, by = c("dataset", "genome")) %>%   # genomes analysed (with expression data)
  inner_join(gene_gc %>% select(dataset, genome, Geneid, gc), by = c("dataset", "genome", "Geneid")) %>%
  group_by(dataset, genome, defense_system, defense_type) %>%
  summarize(gc = median(gc), .groups = "drop") %>%
  mutate(gc_percentile = pmap_dbl(list(dataset, genome, gc), function(d, g, x) mean(gene_gc$gc[gene_gc$dataset == d & gene_gc$genome == g] < x) * 100)) %>%
  arrange(dataset, genome, defense_system)

tables = list(genesets = set_table, system_sets = system_sets, system_gc = system_gc, at_condition_r2 = at_r2,
              hns_targets = bind_rows(hns_rows), top_genes = top_genes)
map_int(tables, nrow)

# Write the tables -----

write_result_tables(tables, genesets_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
