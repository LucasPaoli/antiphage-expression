# The goal of this script is to compute the iModulons expression summaries and correlations behind the revised iModulons
# panels (Figures 2 and 4, supplementary figures), from the uncentred expression table (02-data-process-imodulons-uncentred.R).
# Correlations are computed for every option (00-utilities imodulons_matrices): across samples or condition means
# (replicate samples averaged by project and condition, iModulonDB sample tables), on uncentred, project-centred or
# reference-centred (iModulonDB X, the preprint) values, with Pearson and Spearman; a defense system is the median of
# its genes, as in the original analyses. figure-imodulons.R shows display_imodulons_samples and display_centring.
#
# Inputs from Google Sheets (curated tables): defense islands (suppl_table_1_ss, tab "iModulons defense islands").
# Outputs (04-imodulons/, read by figure-imodulons.R and figure-imodulons-global-local.R):
#   IMODULONS-GENE-SUMMARY.tsv.gz  : one row per gene (median rank, CLR median, quartiles, SD, max - min across samples,
#                                    and max - min across conditions, replicate samples averaged: log2fc_condition)
#   IMODULONS-DEFENSE-RANKS.tsv.gz : rank percentile of every defense gene in every sample
#   main-02de-imodulons-correlations.xlsx    : one sheet per table
#     gene_pairs   : defense gene pairs (same system / different systems) and random gene pairs
#     system_pairs : defense system pairs, same island or not (bona fide defense islands)
#     island_pairs : per bona fide island with 2+ systems and adjustment (raw, project centred, AT adjusted, both), median |rho| between its systems
#                    and with the other systems of the compendium (design of Figure 4a, 07-local-regulation)
#     regulators   : candidate local regulators (rules of 00-utilities, as Figure 4c: a TF within regulator_window_bp of an
#                    island core or a lone system, not the regulator of a dedicated operon in the window, or noted indirect
#                    in the islands Sheet), one row per regulator x system pair, option, adjustment and method: |r| with
#                    the system (median CLR of its genes), with the flanking genes (non-defense genes of the window
#                    outside the cores and the candidates) and the median |r| with random gene sets of the system's size
#     candidate_systems : defense systems with a candidate regulator (rules only, whether expressed or not), for the share
#                    of systems with a local or a global regulation
#     known_regulators : known regulator x system pairs of the iModulonDB TRNs ({dataset}/trn.csv), with the size of the
#                    regulator's regulon in its compendium, where the regulator is encoded (distance to the system) and
#                    its class: local (the entry is the system's own locus, or the regulator is encoded within
#                    regulator_window_bp of it), global (elsewhere, regulon of global_regulon_genes genes or more,
#                    spread over the genome) or specific (elsewhere, smaller regulon); 00-utilities
#     system_imodulons : defense system x iModulon pairs (membership_table), with the size of the component, the share of
#                    its genes within regulator_window_bp of the system and the same three classes: a narrow component at
#                    the system's locus is local evidence, a large one global (00-utilities)
#   main-04i-imodulons-regulation.xlsx      : sheet regulation, one row per defense system of the compendia: the evidence of each
#                    class named (regulators_* and imodulons_*), the flags that summarize it, the category and the two
#                    strata of the Sankey. The table behind the Sankey of figure-imodulons-global-local.R, which draws
#                    it without rebuilding it: a reviewed copy saved as main-04i-imodulons-regulation-curated.xlsx is read by the
#                    figure instead, so the classes (judgements on curated annotations) can be corrected by hand and a
#                    rerun of the figure never overwrites them. Rerunning THIS script does overwrite
#                    main-04i-imodulons-regulation.xlsx, never the curated copy
#   review-imodulons-regulator-candidates.tsv : every regulator-like or flagged gene of the windows and the rule applied
# The quorum-sensing analysis (Reviewer 1, 2b) is in 05-marker-vignettes/qs/.

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

transcripto_table = imodulons_transcripto_table   # 02-data-process-imodulons-uncentred.R

correlations_file = paste0(tables_dir, "main-02de-imodulons-correlations.xlsx")   # output: one sheet per table
regulation_file = paste0(tables_dir, "main-04i-imodulons-regulation.xlsx")       # output: the regulation of each system, to curate

n_random_pairs = 300   # random gene pairs per compendium, as in Figure 2h
set.seed(1)

island_adjustments = c("raw", "AT adjusted")
                      # island co-regulation (Figure 4a design): no growth phase in the compendia; the project baselines
                      # (lab, strain, medium) are handled by the centring options (00-utilities imodulons_matrices)
# island co-regulation: computed with each of correlation_methods (00-utilities); figure-imodulons.R shows
# island_correlation_method, as Figure 4a (07-local-regulation/figure-4-islands.R, panel_method)

# Load input data -----

expression = read_tsv(transcripto_table, col_select = c(reference, Geneid, run_accession, rank_percent, clr), show_col_types = FALSE)
references = sort(unique(expression$reference))
defenses = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
  filter(reference %in% references) %>%
  distinct(reference, defense_system, defense_type, defense_subtype, Geneid = imodulons_gene_Id)
assertthat::assert_that(!any(duplicated(defenses$Geneid)), msg = "Well, some genes are in several defense systems")
gff = read_tsv(gff_table, show_col_types = FALSE) %>% filter(!is.na(protein), !is.na(im_gene_id))
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "iModulons") %>% select(reference = genome, Geneid, gc)   # AT adjustment
islands = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defense islands", col_types = "c") %>%   # as text: no list columns from mixed cells
  filter(reference %in% references) %>%
  left_join(gff %>% distinct(protein, .keep_all = TRUE) %>% select(Geneid = protein, im_gene_id), by = "Geneid") %>%
  mutate(bona_fide = as.logical(bona_fide))
message(sprintf("%d compendia, %d defense systems, %d islands", length(references), n_distinct(defenses$defense_system), n_distinct(islands$island_name)))

# Bona fide island of each defense system
island_of = islands %>% filter(bona_fide %in% TRUE, !is.na(defense_system)) %>% distinct(defense_system, island_name) %>% deframe()

# Candidate local regulators, by the rules of Figure 4c (00-utilities): windows around the island cores and the lone
# systems on the genomes of the compendia, regulator-like genes kept or dropped, their systems and flanking genes
im_gene_pos = gff %>% distinct(im_gene_id, .keep_all = TRUE) %>%
  transmute(reference, Chr = seqid, Geneid = im_gene_id, Start = start, End = end, gene_name, product = gene_product)
im_core = islands %>% filter(bona_fide %in% TRUE, !is.na(im_gene_id)) %>% distinct(reference, Geneid = im_gene_id, island = island_name, defense_system)
w = regulator_windows(im_gene_pos, im_core, defenses %>% select(reference, Geneid, defense_system))
sheet_notes = islands %>% filter(!is.na(note), !is.na(im_gene_id)) %>% group_by(Geneid = im_gene_id) %>%
  summarize(sheet_note = paste(sort(unique(note)), collapse = ";"), .groups = "drop")
review = regulator_review(w$window_genes, defenses$Geneid, sheet_notes)
review %>% count(reference, context, candidate) %>% print(n = 50)
candidates = review %>% filter(candidate) %>% distinct(context, reference, window, regulator = Geneid, kind)
regulator_targets = candidates %>%
  inner_join(w$window_systems, by = "window", relationship = "many-to-many") %>%
  left_join(w$window_genes %>% filter(!Geneid %in% defenses$Geneid, !Geneid %in% im_core$Geneid, !Geneid %in% candidates$regulator) %>%
              select(window, flanking = Geneid), by = "window", relationship = "many-to-many") %>%   # a window without flanking genes: NA
  distinct(context, reference, regulator, kind, defense_system, flanking)
candidate_systems = regulator_targets %>% distinct(reference, defense_system, regulator, kind, context)

# Known regulators (iModulonDB TRN of each compendium, {dataset}/trn.csv): the regulons are curated from the literature
# and dominated by the global transcription factors of the species, so a known regulator is not evidence of local
# regulation. A TRN row gives the regulators of one gene as a combination ("RpoD;Crp;LeuO;SlyA;H-NS;StpA"), so the
# combinations are split: the regulon of a regulator is every gene it appears in, and a system has one row per
# individual regulator of its genes. Each known regulator x system pair is then classified (rules and thresholds in
# 00-utilities/regulators.R) as global, local or specific.
empty_trn = tibble(regulator = character(), Geneid = character())
read_trn = function(ref){
  # The trn.csv of a compendium does not always name its columns the same way, and a compendium without a usable one
  # simply has no known regulator: warn and carry on, rather than stopping the pipeline over an annotation file
  file = file.path(data_dir, imodulons_dataset_dict[[ref]], "trn.csv")
  if (!file.exists(file)) { warning("No TRN for ", ref, " (", file, ")"); return(empty_trn) }
  trn = read_csv(file, show_col_types = FALSE)
  pick = function(candidates) { hit = na.omit(match(candidates, tolower(names(trn)))); if (length(hit) > 0) names(trn)[hit[1]] else NA_character_ }
  regulator_col = pick(c("regulator", "regulator_name", "regulon", "tf"))
  gene_col = pick(c("gene_id", "im_gene_id", "gene", "locus_tag", "target"))
  if (is.na(regulator_col) || is.na(gene_col)) {
    warning("No regulator or gene column in ", file, " (columns: ", paste(names(trn), collapse = ", "), "): no known regulator for ", ref)
    return(empty_trn)
  }
  trn %>% transmute(regulator = as.character(.data[[regulator_col]]), Geneid = as.character(.data[[gene_col]])) %>%
    filter(!is.na(regulator), !is.na(Geneid)) %>% distinct()
}
trn = if (file.exists(trn_table)) {   # the compiled TRNs (00-utilities), else each compendium's own file
  read_tsv(trn_table, show_col_types = FALSE) %>% transmute(reference, regulator, Geneid = im_gene_id) %>%
    filter(reference %in% references, !is.na(regulator), !is.na(Geneid)) %>% distinct()
} else map(set_names(references), read_trn) %>% bind_rows(.id = "reference")
trn = trn %>%   # one row per regulator and gene: the TRN gives the regulators of a gene as a combination
  separate_rows(regulator, sep = ";") %>%
  mutate(regulator = str_trim(regulator)) %>%
  filter(regulator != "") %>%
  distinct()
message(sprintf("TRNs: %d regulator-gene pairs, %d regulators, %d of the %d compendia (%s)", nrow(trn),
                n_distinct(paste(trn$reference, trn$regulator)), n_distinct(trn$reference), length(references),
                ifelse(file.exists(trn_table), basename(trn_table), "trn.csv of each compendium")))
regulon_size = trn %>% distinct(reference, regulator, Geneid) %>% count(reference, regulator, name = "regulon_genes")
regulon_size %>% group_by(reference) %>%
  summarize(regulators = n(), median_regulon = median(regulon_genes), max_regulon = max(regulon_genes),
            global_regulators = sum(regulon_genes >= global_regulon_genes), .groups = "drop") %>% print(n = 20)
# Where each regulator is encoded: its own gene, matched by gene id or by gene name (a regulator named after a complex
# or absent from the annotation stays unlocated, and is then classified by its regulon size alone)
regulator_positions = bind_rows(im_gene_pos %>% transmute(reference, key = tolower(Geneid), Geneid),
                                im_gene_pos %>% filter(!is.na(gene_name)) %>% transmute(reference, key = tolower(gene_name), Geneid)) %>%
  distinct(reference, key, Geneid) %>%
  inner_join(im_gene_pos %>% select(reference, Geneid, Chr, Start, End), by = c("reference", "Geneid"))
system_span = defenses %>%
  inner_join(im_gene_pos %>% select(reference, Geneid, Chr, Start, End), by = c("reference", "Geneid")) %>%
  group_by(reference, defense_system, Chr) %>%
  summarize(from = min(Start), to = max(End), .groups = "drop")
# A "regulon" that is in fact an element (a prophage region used as a regulator in some TRNs) is one block of the genome
# rather than a set of targets spread over it: its genes sit on a single contig, within element_span_bp, and are most of
# the genes of that interval (element_gene_share). A regulon picks its targets across the genome and fails all three.
# When the block holds the system, the entry names the system's own locus and not a diffusible regulator, so it is local
# evidence however many genes it has: a region is wider than regulator_window_bp, so the share of its genes at the locus
# does not identify it.
regulon_block = trn %>%
  inner_join(im_gene_pos %>% select(reference, Geneid, Chr, Start, End), by = c("reference", "Geneid")) %>%
  group_by(reference, regulator) %>%
  summarize(contigs = n_distinct(Chr), block_chr = first(Chr), block_from = min(Start), block_to = max(End),
            .groups = "drop")
regulon_block = im_gene_pos %>%
  select(reference, Chr, Geneid, Start) %>%
  inner_join(regulon_block, by = join_by(reference, Chr == block_chr, between(Start, block_from, block_to))) %>%
  count(reference, regulator, name = "block_genes") %>%
  right_join(regulon_block, by = c("reference", "regulator")) %>%
  left_join(regulon_size, by = c("reference", "regulator")) %>%
  transmute(reference, regulator, block_chr, block_from, block_to,
            is_element = contigs == 1 & (block_to - block_from) <= element_span_bp &
              regulon_genes >= element_gene_share * block_genes)
system_locus = system_span %>%
  group_by(reference, defense_system) %>%
  slice(1) %>%   # a system whose genes straddle two contigs: the first, as for the regulator distances
  ungroup() %>%
  transmute(reference, defense_system, sys_chr = Chr, sys_from = from, sys_to = to)

# How concentrated a regulon is at the system's locus: the share of its genes within regulator_window_bp of the system,
# as for the iModulons
regulon_genes_near = trn %>%
  inner_join(im_gene_pos %>% select(reference, Geneid, Chr, Start, End), by = c("reference", "Geneid")) %>%
  inner_join(system_span, by = c("reference", "Chr"), relationship = "many-to-many") %>%
  filter(pmax(0, from - End, Start - to) <= regulator_window_bp) %>%
  distinct(reference, defense_system, regulator, Geneid) %>%
  count(reference, defense_system, regulator, name = "genes_near")
known_regulators = trn %>%
  inner_join(defenses %>% select(reference, Geneid, defense_system), by = c("reference", "Geneid")) %>%
  distinct(reference, defense_system, regulator) %>%
  left_join(regulon_size, by = c("reference", "regulator")) %>%
  left_join(regulon_genes_near, by = c("reference", "defense_system", "regulator")) %>%
  mutate(genes_near = replace_na(genes_near, 0L), share_near = genes_near / regulon_genes) %>%
  mutate(key = tolower(regulator)) %>%
  left_join(regulator_positions %>% rename(regulator_gene = Geneid), by = c("reference", "key"), relationship = "many-to-many") %>%
  left_join(system_span, by = c("reference", "defense_system", "Chr")) %>%
  mutate(distance_bp = ifelse(is.na(from), NA_real_, pmax(0, from - End, Start - to))) %>%
  left_join(regulon_block, by = c("reference", "regulator")) %>%
  left_join(system_locus, by = c("reference", "defense_system")) %>%
  mutate(element_at_locus = replace_na(   # a region, not a gene: a TF of the annotation is never an element
           is.na(regulator_gene) & is_element & block_chr == sys_chr &
             pmax(0, block_from - sys_to, sys_from - block_to) <= regulator_window_bp, FALSE)) %>%
  arrange(reference, defense_system, regulator, distance_bp) %>%   # the closest copy of the regulator; unplaced ones (NA) last
  group_by(reference, defense_system, regulator, regulon_genes, genes_near, share_near) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(reference, defense_system, regulator, regulon_genes, genes_near, share_near, regulator_gene, distance_bp,
            located = !is.na(regulator_gene), element_at_locus,
            class = case_when(element_at_locus ~ "local",   # the entry is the system's own locus, not a regulator
                              regulon_genes >= global_regulon_genes & share_near < local_component_share ~ "global",
                              !is.na(distance_bp) & distance_bp <= regulator_window_bp ~ "local",
                              .default = "specific"))
known_regulators %>% count(class) %>% print()
known_regulators %>% distinct(reference, defense_system, class) %>% count(class, name = "systems") %>% print()

# iModulons of each defense system, classified by the same logic (00-utilities): an iModulon is a data-driven component,
# and a narrow one can be the system's own locus (a prophage or defense component) rather than a global regulon. For each
# system x iModulon pair: the size of the component and the share of its genes that lie within regulator_window_bp of
# the system; local (that share at least local_component_share), global (global_regulon_genes genes or more) or specific.
membership = read_tsv(membership_table, show_col_types = FALSE) %>%
  transmute(reference, set_id = as.integer(iModulon), Geneid = Geneim) %>%
  filter(reference %in% references)
component_size = membership %>% distinct(reference, set_id, Geneid) %>% count(reference, set_id, name = "component_genes")
# Names of the components ({dataset}/iM_table.csv, k = the iModulon of the membership; as 03-gene-sets,
# which checks that the table and the membership agree): a component is unreadable as a number alone
imodulon_labels = map_dfr(intersect(names(imodulons_dataset_dict), references), function(ref){
  file = paste0(data_dir, imodulons_dataset_dict[ref], "/iM_table.csv")
  if (!file.exists(file)) { warning("No iM_table.csv for ", ref, " (", file, "): its iModulons keep their number"); return(tibble()) }
  table = read_csv(file, show_col_types = FALSE, guess_max = 10000)
  table %>% transmute(reference = ref, set_id = as.integer(k), set_name = as.character(name),
                      set_category = if ("category" %in% names(table)) as.character(category) else NA_character_)
})
component_genes_near = membership %>%   # component genes within a window of a system of the same contig
  inner_join(im_gene_pos %>% select(reference, Geneid, Chr, Start, End), by = c("reference", "Geneid")) %>%
  inner_join(system_span, by = c("reference", "Chr"), relationship = "many-to-many") %>%
  filter(pmax(0, from - End, Start - to) <= regulator_window_bp) %>%
  distinct(reference, defense_system, set_id, Geneid) %>%
  count(reference, defense_system, set_id, name = "genes_near")
system_imodulons = membership %>%
  inner_join(defenses %>% select(reference, Geneid, defense_system), by = c("reference", "Geneid")) %>%
  distinct(reference, defense_system, set_id) %>%
  left_join(if (nrow(imodulon_labels) > 0) imodulon_labels else tibble(reference = character(), set_id = integer(), set_name = character(), set_category = character()),
            by = c("reference", "set_id")) %>%
  left_join(component_size, by = c("reference", "set_id")) %>%
  left_join(component_genes_near, by = c("reference", "defense_system", "set_id")) %>%
  mutate(genes_near = replace_na(genes_near, 0L), share_near = genes_near / component_genes,
         class = case_when(component_genes >= global_regulon_genes & share_near < local_component_share ~ "global",
                           share_near >= local_component_share ~ "local",
                           .default = "specific"))   # the same rule as the known regulators, which have a position too
system_imodulons %>% count(class) %>% print()
system_imodulons %>% distinct(reference, defense_system, class) %>% count(class, name = "systems") %>% print()

# Regulation of each defense system (the table behind the Sankey) -----

# One row per defense system encoded by a compendium, with the evidence of each class named (the regulators of the TRN,
# the iModulons by name when their compendium has one), the flags that summarize it and the stratum the system is drawn
# under on each axis of the Sankey (figure-imodulons-global-local.R, which only draws this table).
# The classes of the TRN regulators and of the iModulons are judgements on curated annotations, so the table is meant to
# be curated: a reviewed copy saved as main-04i-imodulons-regulation-curated.xlsx (same folder, same columns) is read by the
# figure instead of this file. Only the six evidence columns need editing there, and only to move an item from one class
# to another: the figure re-derives the flags, the category and both strata from them, so a curated table cannot
# disagree with itself.
systems_with = function(x, cl) with(x[x$class == cl, ], paste(reference, defense_system))   # system keys of a class
# Every system of the compendia (the Sankey counts systems, not profiles). The Sheet holds only the systems with
# expression data, so a system without any is out of the Sankey as it is out of every other analysis
regulation_systems = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
  filter(reference %in% names(sp_names)) %>% distinct(reference, defense_system)
named_evidence = function(x, label, prefix){
  out = x %>% mutate(label = {{ label }}) %>%
    group_by(reference, defense_system, class) %>%
    summarize(names = paste(sort(unique(label)), collapse = ";"), .groups = "drop") %>%
    pivot_wider(names_from = class, values_from = names, names_prefix = prefix)
  for (missing in setdiff(paste0(prefix, c("local", "global", "specific")), names(out))) out[[missing]] = NA_character_   # a class nobody has
  out %>% select(reference, defense_system, all_of(paste0(prefix, c("local", "global", "specific"))))
}
regulation_table = regulation_systems %>%
  mutate(key = paste(reference, defense_system), species = sp_names[reference],
         known_local = key %in% systems_with(known_regulators, "local"), known_global = key %in% systems_with(known_regulators, "global"),
         known_specific = key %in% systems_with(known_regulators, "specific"),
         im_local = key %in% systems_with(system_imodulons, "local"), im_global = key %in% systems_with(system_imodulons, "global"),
         im_specific = key %in% systems_with(system_imodulons, "specific"),
         candidate = key %in% paste(candidate_systems$reference, candidate_systems$defense_system)) %>%
  select(-key) %>%
  regulation_strata() %>%   # 00-utilities: is_local, is_global, category and the two strata, from the flags
  relocate(reference, species, defense_system) %>%
  left_join(named_evidence(known_regulators, regulator, "regulators_"), by = c("reference", "defense_system")) %>%
  left_join(named_evidence(system_imodulons, coalesce(set_name, as.character(set_id)), "imodulons_"), by = c("reference", "defense_system")) %>%
  arrange(reference, defense_system)
regulation_table %>% count(category) %>% print()
regulation_table %>% count(local_stratum, global_stratum) %>% print(n = 20)
# What the classification changes: systems counted as locally regulated when any TRN regulator counts and globally
# regulated when any iModulon counts (the preprint rule), against the rules above (where the regulator is encoded, how
# large the regulon or the component is)
regulation_table %>% summarize(systems = n(),
                               known_any = sum(known_local | known_global | known_specific), known_local = sum(known_local),
                               known_global_only = sum(known_global & !known_local), known_specific_only = sum(known_specific & !known_local & !known_global),
                               im_any = sum(im_local | im_global | im_specific), im_global = sum(im_global),
                               im_local_only = sum(im_local & !im_global), im_specific_only = sum(im_specific & !im_local & !im_global)) %>% print(width = 200)
known_regulators %>% count(class, regulon_genes >= global_regulon_genes) %>% print(n = 10)
system_imodulons %>% count(class, component_genes >= global_regulon_genes) %>% print(n = 10)
write_result_tables(list(regulation = regulation_table), regulation_file)   # 00-utilities: one sheet per table

# Gene summaries -----

gene_summary = expression %>%
  group_by(reference, Geneid) %>%
  summarize(median_rank_percent = median(rank_percent), median_clr = median(clr),
            q1_clr = quantile(clr, 0.25), q3_clr = quantile(clr, 0.75), sd_clr = sd(clr),
            log2fc = max(clr) - min(clr),   # max - min CLR across samples, as in Figure 2g
            n_samples = n(), .groups = "drop") %>%
  left_join(defenses, by = c("reference", "Geneid"))
defense_ranks = expression %>% inner_join(defenses %>% select(reference, Geneid, defense_system, defense_type), by = c("reference", "Geneid"))

# Dynamic range across conditions (Figure 2g): replicate samples averaged by condition (project and condition of the
# iModulonDB sample table, {dataset}/sample_table.csv, as in 06-at-rich-silencing/salt), then max - min of the condition means.
# Samples without a condition (or a compendium without a sample table) count as their own condition.
im = imodulons_matrices(expression)   # 00-utilities: matrices per option, sample tables
conditions = im$meta %>% filter(!is.na(condition_id))
condition_range = expression %>%
  left_join(conditions, by = c("reference", "run_accession")) %>%
  mutate(condition_id = coalesce(condition_id, run_accession)) %>%
  group_by(reference, Geneid, condition_id) %>%
  summarize(clr = mean(clr), .groups = "drop") %>%
  group_by(reference, Geneid) %>%
  summarize(log2fc_condition = max(clr) - min(clr), n_conditions = n(), .groups = "drop")
gene_summary = gene_summary %>% left_join(condition_range, by = c("reference", "Geneid"))
gene_summary %>% group_by(reference) %>% summarize(samples = max(n_samples), conditions = max(n_conditions))

# Correlations, compendium by compendium -----

pair_cor = function(mat, pairs, method){
  # r of each pair of columns (two-column matrix of gene ids), from the standardised columns (Spearman: of their ranks)
  x = mat[, unique(c(pairs[, 1], pairs[, 2])), drop = FALSE]
  if (method == "spearman") x = rank_columns(x)
  z = scale(x)
  colSums(z[, pairs[, 1], drop = FALSE] * z[, pairs[, 2], drop = FALSE]) / (nrow(z) - 1)
}

# One row per sampled iModulon pair, dropped when a gene is missing from the matrix of this option
im_pairs = function(pairs, genes, type, mat, method, ref){
  pairs = pairs[pairs[, 1] %in% genes & pairs[, 2] %in% genes, , drop = FALSE]
  if (nrow(pairs) == 0) return(tibble())
  tibble(reference = ref, Gene1 = pairs[, 1], Gene2 = pairs[, 2], type = type, corr = pair_cor(mat, pairs, method))
}

gene_pairs = tibble()
system_pairs = tibble()
island_pairs = tibble()
regulators = list()
for (ref in references){
  ref_genes = sort(unique(expression$Geneid[expression$reference == ref]))
  random = t(replicate(n_random_pairs, sample(ref_genes, 2)))   # the same random pairs for every option
  # iModulon gene pairs, the counterpart of the defense pairs (panel C of Suppl. Figure 2): two genes of one component against two
  # genes of two components, sampled to the size of the random set and fixed for every option
  ref_members = membership %>% filter(reference == ref, Geneid %in% ref_genes) %>% distinct(set_id, Geneid)
  same_component = ref_members %>% group_by(set_id) %>% filter(n() > 1) %>%
    summarize(pair = list(t(replicate(n_random_pairs, sample(Geneid, 2)))), .groups = "drop")
  im_same = if (nrow(same_component) == 0) matrix(character(), 0, 2) else {
    all_pairs = do.call(rbind, same_component$pair)
    all_pairs[sample(nrow(all_pairs), min(n_random_pairs, nrow(all_pairs))), , drop = FALSE]
  }
  # Different components: one gene from each of two components that share no gene
  by_component = split(ref_members$Geneid, ref_members$set_id)
  im_different = if (length(by_component) < 2) matrix(character(), 0, 2) else {
    t(replicate(n_random_pairs, {
      two = sample(length(by_component), 2)
      c(sample(by_component[[two[1]]], 1), sample(by_component[[two[2]]], 1))
    }))
  }
  im_different = im_different[im_different[, 1] != im_different[, 2], , drop = FALSE]   # a gene in both components
  # Candidate regulators: the same genes and the same random sets (non-defense genes of the system's size) for every option
  common_genes = reduce(map(transpose(im$options), ~ colnames(im$get(ref, .x$samples, .x$centring))), intersect)
  ref_targets = regulator_targets %>% filter(reference == ref, regulator %in% common_genes)
  ref_background = setdiff(common_genes, defenses$Geneid)
  regulator_sets = withr::with_seed(match(ref, references), map(set_names(unique(ref_targets$regulator)), function(g){   # own seed: the random gene pairs above stay as they were
    x = ref_targets %>% filter(regulator == g)
    system_genes = defenses %>% filter(defense_system %in% x$defense_system, Geneid %in% common_genes)
    systems = split(system_genes$Geneid, system_genes$defense_system)
    list(x = x, systems = systems, flanking = setdiff(intersect(unique(x$flanking), common_genes), g),
         random_sets = map(lengths(systems), function(n) replicate(regulator_n_random_sets, sample(setdiff(ref_background, g), n), simplify = FALSE)))
  }))
  for (o in transpose(im$options)){
  tag = function(x) x %>% mutate(samples = o$samples, centring = o$centring, .before = 1)
  mat = im$get(ref, o$samples, o$centring)
  genes = colnames(mat)
  ref_defenses = defenses %>% filter(reference == ref, Geneid %in% genes)
  systems = sort(unique(ref_defenses$defense_system))
  if (length(systems) == 0) next

  # Defense gene pairs (same system / different systems) and random gene pairs
  kept = random[random[, 1] %in% genes & random[, 2] %in% genes, , drop = FALSE]
  for (method in correlation_methods){
    r_defense = cor(mat[, ref_defenses$Geneid, drop = FALSE], method = method)
    gene_pairs = bind_rows(gene_pairs, tag(bind_rows(
      as_tibble(t(combn(ref_defenses$Geneid, 2)), .name_repair = ~ c("Gene1", "Gene2")) %>%
        mutate(reference = ref,
               type = ifelse(ref_defenses$defense_system[match(Gene1, ref_defenses$Geneid)] == ref_defenses$defense_system[match(Gene2, ref_defenses$Geneid)],
                             "Same defense system", "Different defense systems"),
               corr = r_defense[cbind(Gene1, Gene2)]),
      tibble(reference = ref, Gene1 = kept[, 1], Gene2 = kept[, 2], type = "Random gene pairs", corr = pair_cor(mat, kept, method)),
      im_pairs(im_same, genes, "Same iModulon", mat, method, ref),
      im_pairs(im_different, genes, "Different iModulons", mat, method, ref)) %>%
        mutate(method = method)))
  }

  # AT-rich profile of the AT adjustment (median of the non-defense genes of GC decile at_profile_decile, as the vignettes)
  bg_gc = gene_gc %>% filter(reference == ref, Geneid %in% genes, !Geneid %in% ref_defenses$Geneid, !is.na(gc))
  at_profile = profiles(mat, list(bg_gc$Geneid[gc_decile(bg_gc$gc, bg_gc$gc) == at_profile_decile]))[, 1]
  adjusted_mats = map(set_names(island_adjustments), ~ adjust_matrix(mat, .x, at_profile))   # raw, AT adjusted

  # System pairs (median of their genes in each sample), with the bona fide island of each system, per adjustment
  for (adjustment in island_adjustments){
    profiles_adj = profiles(adjusted_mats[[adjustment]], split(ref_defenses$Geneid, ref_defenses$defense_system))[, systems, drop = FALSE]
    r_systems = cor(profiles_adj)
    rho_systems = cor(profiles_adj, method = "spearman")   # robustness of the island comparison (supplementary)
    if (length(systems) > 1){
      system_pairs = bind_rows(system_pairs, tag(
        as_tibble(t(combn(systems, 2)), .name_repair = ~ c("defense_system_1", "defense_system_2")) %>%
          mutate(adjustment = adjustment, reference = ref, island_1 = unname(island_of[defense_system_1]), island_2 = unname(island_of[defense_system_2]),
                 localization = ifelse(!is.na(island_1) & !is.na(island_2) & island_1 == island_2, "Same island", "Different islands"),
                 corr = r_systems[cbind(defense_system_1, defense_system_2)], rho = rho_systems[cbind(defense_system_1, defense_system_2)])))
    }
  }

  # Island co-regulation, as Figure 4a: per bona fide island with 2+ systems, median |rho| between its systems and between its
  # systems and the other systems of the compendium, raw and AT adjusted (AT-rich profile: median of the non-defense
  # genes of GC decile at_profile_decile in the same matrix, as the vignettes, 00-utilities)
  ref_island_of = island_of[names(island_of) %in% systems]
  for (adjustment in island_adjustments){
    adjusted_profiles = profiles(adjusted_mats[[adjustment]], split(ref_defenses$Geneid, ref_defenses$defense_system))
    for (method in correlation_methods){
      rho = cor(adjusted_profiles, method = method)
      for (island in unique(ref_island_of)){
        same = names(ref_island_of)[ref_island_of == island]
        elsewhere = setdiff(colnames(rho), same)
        if (length(same) < 2 || length(elsewhere) == 0) next
        within = rho[same, same][upper.tri(diag(length(same)))]
        island_pairs = bind_rows(island_pairs, tag(
          tibble(method = method, adjustment = adjustment, reference = ref, island = island, context = c("Other system, same island", "Systems elsewhere"),
                 n_pairs = c(length(within), length(same) * length(elsewhere)),
                 median_abs_r = c(median(abs(within)), median(abs(rho[same, elsewhere]))), median_r = c(median(within), median(rho[same, elsewhere])))))
      }
    }
  }

  # Candidate regulators, one row per regulator x system pair (as Figure 4c, 00-utilities regulator_pair_correlations)
  for (g in names(regulator_sets)) for (adjustment in island_adjustments) for (method in correlation_methods){
    rs = regulator_sets[[g]]
    if (length(rs$systems) == 0) next
    regulators[[length(regulators) + 1]] = tag(regulator_pair_correlations(adjusted_mats[[adjustment]], g, rs$systems, rs$flanking, rs$random_sets, method) %>%
      left_join(rs$x %>% distinct(defense_system, context, kind), by = "defense_system") %>%
      mutate(reference = ref, regulator = g, adjustment = adjustment, method = method))
  }
  message(sprintf("  %s (%s, %s): %d samples, %d genes, %d defense systems", ref, o$samples, o$centring, nrow(mat), length(genes), length(systems)))
  }
}

# Write the tables -----

gene_summary %>% arrange(reference, Geneid) %>% write_tsv(paste0(tables_dir, "IMODULONS-GENE-SUMMARY.tsv.gz"))
defense_ranks %>% arrange(reference, Geneid, run_accession) %>% write_tsv(paste0(tables_dir, "IMODULONS-DEFENSE-RANKS.tsv.gz"))

tables = list(gene_pairs = gene_pairs %>% select(samples, centring, method, reference, Gene1, Gene2, type, corr),
              system_pairs = system_pairs %>% select(samples, centring, adjustment, reference, defense_system_1, defense_system_2, island_1, island_2, localization, corr, rho),
              island_pairs = island_pairs,
              regulators = bind_rows(regulators) %>%
                left_join(im_gene_pos %>% select(regulator = Geneid, product), by = "regulator") %>%
                relocate(samples, centring, method, adjustment, context, reference, regulator, product, kind, defense_system),
              candidate_systems = candidate_systems,
              known_regulators = known_regulators,
              system_imodulons = system_imodulons)
map_int(tables, nrow)
write_result_tables(tables, correlations_file)   # 00-utilities: one sheet per table (1M+ rows as tsv.gz)
write_tsv(review, paste0(tables_dir, "review-imodulons-regulator-candidates.tsv"))   # the rules, gene by gene
