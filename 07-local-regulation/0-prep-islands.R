# The goal of this script is to prepare the Picard-T panels of Figure 4 on island-level regulation and local
# regulators (figure-4-islands.R):
# Islands are the genes flagged bona fide in the Sheet (the core; subislands are islands of their own), and islands at
# the same chromosomal position in several strains form a locus (shared flanking genes), the unit of panel a's grouping.
# Flanking genes: the non-defense genes within regulator_window_bp of the core (not the leading / trailing genes of the Sheet,
# which flank the candidate island: where only part of it is bona fide, they lie 17-34 genes from the core).
#   a. island co-expression by genomic context, at the system level (as from Figure 3: a system's expression is the median
#      CLR of its genes, 00-utilities profiles): each defense system of a bona fide island against the other systems of
#      its island, the non-defense genes embedded in the island on a TU of the system / on other TUs, the flanking genes
#      (each gene set summarised by its median CLR, as a system), and the systems elsewhere in the genome. Correlations
#      after each of island_adjustments (00-utilities adjust_matrix): raw and AT adjusted. The global layer (the
#      AT-rich / H-NS axis of Figure 3) moves most defense systems together and
#      raises the correlation of any two systems of a genome (the baseline: systems elsewhere); the adjusted
#      correlations ask whether an island adds co-regulation beyond that layer. Co-regulation, not co-expression: a
#      local regulator that activates one system and represses another links them as much as one that activates both,
#      so the unit is |r| (as the preprint); signed r kept in the table. Summarised per island (median |r| per
#      context), the island being the unit of the tests (the correlations of an island share its systems)
#   c. candidate local regulators, found by rules, the same in islands and next to lone systems (systems outside the
#      island cores): (1) a CDS within regulator_window_bp of an island core (each subisland its own) or of a lone system; (2) its
#      product names a transcription factor family or domain (regulator_tf_pattern; a bare "DNA-binding protein" is not one); (3)
#      unless a gene of its dedicated operon lies in the same window (a gene name xxxR, e.g. dhaR, agaR, tetR(B), with a
#      gene of the same prefix nearby: a regulator of a local metabolic, resistance or plasmid operon; far from such
#      targets it is kept, as a possibly repurposed TF); plus the genes noted regulator_indirect_notes in the islands Sheet
#      (regulators without a DNA-binding domain: AgrB, response receiver proteins), reported as indirect. Checks: the
#      tested TFs are all picked up with their tested systems (stops otherwise); island candidates not flagged
#      "candidate_regulator" in the Sheet are listed. review-regulator-candidates.tsv has every regulator-like or
#      flagged gene of the windows with the rule that keeps or drops it. Each candidate, at the system level: |r| of the
#      regulator with its system (median CLR of its genes), with the flanking genes (the non-defense genes of the
#      window, outside the cores and the candidates; median CLR), and with
#      random sets of non-defense genes of the system's size (median |r| over regulator_n_random_sets: the expected |r| with a
#      profile of that many genes, as a median of more genes is smoother); the regulator being the unit; the TFs tested
#      with the reporters are flagged
# The island example (b) is drawn in figure-4-islands.R from the same tables.
# Every correlation is computed with each of correlation_methods and sample_kinds (00-utilities: Pearson / Spearman,
# across conditions / runs), and each adjustment (island_adjustments, regulator_adjustments); figure-4-islands.R shows
# one (panel_method, display_samples, panel_a_adjustment, panel_c_adjustment) and writes the others as tables.
#
# Output: 07-local-regulation/main-04bcd-islands.xlsx, one sheet per table, read by figure-4-islands.R
#   island_pairs   : per option (samples, method, adjustment), island (core or subisland), candidate island, locus and context, median |r|
#                    (median_abs_r, panel a), median r and number of system-level correlations (n_pairs)
#   regulators     : per option (samples, method, adjustment), candidate regulator and target system, context (island / lone system), |r| with the system,
#                    the flanking genes and random gene sets (abs_r_random), sign of r with the system, tested (reporter), and for
#                    the tested pairs the reporter effect in LB (the strongest of the system's promoters: lowest q) and its q
#   island_genes   : genes of the example island with position, TU and label (panel b)
# and 07-local-regulation/review-regulator-candidates.tsv (the rules, gene by gene, to check the curation)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")                                 # 04
islands_file = paste0(tables_dir, "main-04bcd-islands.xlsx")   # output: one sheet per table

regulator_adjustments = adjustment_levels   # panel c (00-utilities: raw, AT adjusted)
# candidate regulators: the rules and their parameters (regulator_window_bp, regulator_tf_pattern...) are in 00-utilities,
# shared with the iModulons species (04-imodulons/0-prep-imodulons.R)
island_adjustments = adjustment_levels   # panel a (00-utilities: raw, AT adjusted); figure-4-islands.R shows one, the
                                          # supplementary panel both
random_seed = 1
island_example = "NILS44-contig_1-cantidate_island_1"   # panel b (bona fide island, HTH regulator tested)
locus_min_jaccard = 0.3   # loci: candidate islands of different strains at the same chromosomal position, i.e. sharing their
                          # flanking genes (Jaccard index of the named leading / trailing genes >= 0.3, connected components);
                          # e.g. the immigration control region (hsd / mcr / mrr, between yjiA and yjiN) in 8 strains

# Load input data -----

expression = map(set_names(sample_kinds), picardt_expression)   # 00-utilities: conditions and runs
islands = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defense islands", col_types = "c") %>%
  mutate(bona_fide = as.logical(bona_fide))
defense = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, Geneid, defense_system, defense_type, defense_subtype, defense_annotation)
island_tus = read_result_table(defense_tus_file, "island_genes") %>% distinct(Geneid, tu_id)
tested = readxl::read_excel(tf_reporter_file, sheet = "constructs", col_types = "text") %>% distinct(pCW, strain, TF, TF_locus_tag, target_loci)
reporter_effects = readxl::read_excel(tf_reporter_file, sheet = "effects") %>% transmute(pCW = pcw, effect = as.numeric(effect), q_BH = as.numeric(q_BH))   # LB, 0-prep-TF-data.R
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T") %>% select(reference = genome, Geneid, gc)
strains = sort(unique(defense$reference))
cds = map_dfr(strains, ~ read_bakta_cds(paste0(genome_dir, .x, "/", .x, "-bakta/", .x, ".gff3")) %>% mutate(reference = .x, .before = 1)) %>%   # 00-utilities
  group_by(reference, Chr) %>% mutate(index = row_number()) %>% ungroup()

# Sanity checks
assertthat::assert_that(all(c("bona_fide", "note", "gene_type", "island_name", "subisland", "Gene", "Product") %in% names(islands)))
assertthat::assert_that(mean(defense$Geneid %in% cds$Geneid) > 0.9, msg = "Well, most defense genes are not in the Bakta CDS")
assertthat::assert_that(all(island_adjustments %in% adjustment_levels))
assertthat::assert_that(mean(defense$Geneid %in% gene_gc$Geneid) > 0.9, msg = "Well, most defense genes have no GC content (Picard-T)")

# Process the input data -----

# Islands are the genes flagged bona_fide (the core): systems of a candidate island left unflagged (e.g. BREX and Dnd in
# the ECOR-46 candidate island) are not island systems, and the subislands of a candidate island (ECOR-46) are two islands.
# Windows: regulator_window_bp around each island core (each subisland its own) and each lone system (systems outside the cores),
# on the Bakta coordinates; flanking genes: the non-defense genes of a window outside every core.
islands = islands %>% mutate(island = ifelse(is.na(subisland), island_name, paste(island_name, subisland, sep = "-")))
core = islands %>% filter(bona_fide %in% TRUE)
bona_fide_islands = islands %>% filter(island_name %in% core$island_name)
in_island_systems = core %>% filter(!is.na(defense_system)) %>% distinct(defense_system, island, island_name)
gene_pos = cds %>% select(reference, Chr, Geneid, Start, End, gene_name, product)
w = regulator_windows(gene_pos, core %>% distinct(reference, Geneid, island, defense_system), defense)   # 00-utilities
windows = w$windows; window_genes = w$window_genes; window_systems = w$window_systems
island_flanking = window_genes %>% filter(context == "Island", !Geneid %in% core$Geneid, !Geneid %in% defense$Geneid) %>% distinct(island = window, Geneid)
core %>% group_by(island) %>% summarize(n_systems = n_distinct(na.omit(defense_system)), .groups = "drop") %>% count(n_systems, name = "n_islands")

# Loci: candidate islands (bona fide or not: the position is what is shared) linked when their named flanking genes overlap
flank_names = islands %>% filter(gene_type %in% c("leading", "trailing"), !is.na(Gene)) %>% distinct(island_name, Gene)
links = flank_names %>%
  inner_join(flank_names, by = "Gene", relationship = "many-to-many", suffix = c("1", "2")) %>%
  filter(island_name1 < island_name2) %>%
  count(island_name1, island_name2, name = "shared") %>%
  left_join(count(flank_names, island_name1 = island_name, name = "n1"), by = "island_name1") %>%
  left_join(count(flank_names, island_name2 = island_name, name = "n2"), by = "island_name2") %>%
  filter(shared / (n1 + n2 - shared) >= locus_min_jaccard)
locus_of = set_names(seq_along(unique(islands$island_name)), unique(islands$island_name))
repeat {   # connected components: each island takes the smallest label among its links, until stable
  before = locus_of
  for (k in seq_len(nrow(links))) locus_of[c(links$island_name1[k], links$island_name2[k])] = min(locus_of[c(links$island_name1[k], links$island_name2[k])])
  if (identical(before, locus_of)) break
}
loci = tibble(island_name = names(locus_of), locus_id = unname(locus_of))
locus_names = loci %>%   # name: the flanking gene shared by most islands of the locus and found at no other locus
  inner_join(flank_names, by = "island_name") %>%
  count(locus_id, Gene) %>%
  group_by(Gene) %>% filter(n_distinct(locus_id) == 1) %>% ungroup() %>%
  group_by(locus_id) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(locus_id, locus = paste("near", Gene))
loci = loci %>% left_join(locus_names, by = "locus_id") %>%
  mutate(locus = coalesce(locus, paste("locus", locus_id))) %>%
  select(island_name, locus)
loci %>% left_join(islands %>% distinct(island_name, reference), by = "island_name") %>% filter(island_name %in% core$island_name) %>%
  group_by(locus) %>% summarize(n_islands = n(), strains = paste(reference, collapse = ", "), .groups = "drop") %>% arrange(desc(n_islands)) %>% print(n = 40)

# a. Island co-expression by context, at the system level, strain by strain and for each adjustment. Genes of the islands
# with their TU (genes off the TU map: their own TU); AT-rich profile: median CLR of the non-defense genes of GC decile
# at_profile_decile (as the vignettes, 00-utilities)
island_gene_tus = bind_rows(
  core %>% select(reference, island_name, island, Geneid, gene_type, defense_system),
  island_flanking %>%
    inner_join(core %>% distinct(reference, island_name, island), by = "island") %>%
    mutate(gene_type = "flanking", defense_system = NA_character_)) %>%
  left_join(island_tus, by = "Geneid") %>%
  mutate(tu_id = coalesce(tu_id, Geneid))
island_gene_tus %>% count(gene_type)

system_level = list()
for (s in sort(unique(island_gene_tus$reference))){
 for (samples in sample_kinds){
  mat = clr_matrix(expression[[samples]] %>% filter(reference == s) %>% select(sample, Geneid, clr))   # 00-utilities
  bg_gc = gene_gc %>% filter(reference == s, Geneid %in% colnames(mat), !Geneid %in% defense$Geneid, !is.na(gc))
  at_profile = profiles(mat, list(bg_gc$Geneid[gc_decile(bg_gc$gc, bg_gc$gc) == at_profile_decile]))[, 1]
  strain_defense = defense %>% filter(reference == s, Geneid %in% colnames(mat))
  systems = split(strain_defense$Geneid, strain_defense$defense_system)
  strain_islands = island_gene_tus %>% filter(reference == s)
  for (adjustment in island_adjustments){
   adjusted = adjust_matrix(mat, adjustment, at_profile)
   system_profiles = profiles(adjusted, systems)
   for (method in correlation_methods){
    r_systems = cor(system_profiles, method = method)
    r_set = function(system, genes){   # r of a system with the median CLR of a gene set (NA if none expressed)
      genes = intersect(genes, colnames(adjusted))
      if (length(genes) == 0) return(NA_real_)
      cor(system_profiles[, system], profiles(adjusted, list(genes))[, 1], method = method)
    }
    for (i in unique(strain_islands$island)){
      g = strain_islands %>% filter(island == i)
      in_island = intersect(unique(na.omit(g$defense_system[g$gene_type == "defense"])), colnames(system_profiles))
      if (length(in_island) == 0) next
      embedded = g %>% filter(gene_type == "embedded")
      flanking = g %>% filter(!gene_type %in% c("defense", "embedded"))
      per_system = map_dfr(in_island, function(k){
        tus = g$tu_id[g$defense_system %in% k]
        tibble(context = c("Embedded genes, same TU", "Embedded genes, other TU", "Flanking genes"),
               r = c(r_set(k, embedded$Geneid[embedded$tu_id %in% tus]), r_set(k, embedded$Geneid[!embedded$tu_id %in% tus]),
                     r_set(k, flanking$Geneid)))
      })
      system_level[[length(system_level) + 1]] = bind_rows(
        if (length(in_island) > 1) tibble(context = "Other system, same island", r = r_systems[in_island, in_island][upper.tri(diag(length(in_island)))]),
        tibble(context = "Systems elsewhere", r = as.vector(r_systems[in_island, setdiff(colnames(r_systems), in_island)])),
        per_system) %>%
        filter(!is.na(r)) %>%
        mutate(samples = samples, method = method, adjustment = adjustment, reference = s, island = i)
    }
   }
  }
 }
}
system_level = bind_rows(system_level)

island_summary = system_level %>%
  group_by(samples, method, adjustment, reference, island, context) %>%
  summarize(n_pairs = n(), median_abs_r = median(abs(r)), median_r = median(r), .groups = "drop") %>%
  left_join(island_gene_tus %>% distinct(island, island_name), by = "island") %>%
  left_join(loci, by = "island_name") %>%
  relocate(island_name, locus, .after = island)
island_summary %>% group_by(samples, method, adjustment, context) %>%
  summarize(n_islands = n(), n_correlations = sum(n_pairs), median_abs_r = round(median(median_abs_r), 2), median_r = round(median(median_r), 2),
            .groups = "drop") %>% print(n = 20)

# c. Candidate local regulators, by rules (header): every gene of the windows, kept if its product names a TF and no gene
# of its dedicated operon lies in the window, or if noted indirect in the islands Sheet
sheet_notes = islands %>% filter(!is.na(note)) %>% group_by(Geneid) %>% summarize(sheet_note = paste(sort(unique(note)), collapse = ";"), .groups = "drop")
review = regulator_review(window_genes, defense$Geneid, sheet_notes) %>% mutate(tested = Geneid %in% tested$TF_locus_tag)   # 00-utilities
review %>% count(context, candidate, reason = str_remove(reason, ":.*")) %>% print(n = 30)

tested_pairs = tested %>%   # the tested TFs and their tested systems (constructs Sheet, target_loci), with the reporter effect in LB
  separate_rows(target_loci, sep = ";") %>%
  transmute(pCW, reference = strain, regulator = TF_locus_tag, TF, Geneid = str_trim(target_loci)) %>%
  inner_join(defense %>% select(Geneid, defense_system), by = "Geneid") %>%
  distinct(pCW, reference, regulator, TF, defense_system) %>%
  left_join(reporter_effects, by = "pCW") %>%
  group_by(reference, regulator, TF, defense_system) %>%   # a system tested on several promoters (Dnd/Dpt): its strongest significant effect
  summarize(reporter_q = min(q_BH), reporter_effect = effect[which.min(q_BH)], .groups = "drop") %>%
  filter(reference %in% strains)
# Tested regulators that are genes of their tested system (AbiEi of AbiE, the positive control of regulation): not in the
# scan (defense genes), added with their tested system; their system's profile leaves them out (the loop below)
controls = tested_pairs %>% filter(regulator %in% defense$Geneid) %>%
  inner_join(window_systems, by = "defense_system") %>%
  inner_join(windows %>% distinct(window, context), by = "window") %>%
  transmute(context, reference, window, regulator, kind = "TF")
candidates = review %>% filter(candidate) %>% distinct(context, reference, window, regulator = Geneid, kind) %>%
  bind_rows(controls %>% select(context, reference, window, regulator, kind))
regulator_targets = candidates %>%
  inner_join(window_systems, by = "window", relationship = "many-to-many") %>%
  left_join(window_genes %>% filter(!Geneid %in% defense$Geneid, !Geneid %in% core$Geneid, !Geneid %in% candidates$regulator) %>%
              select(window, flanking = Geneid), by = "window", relationship = "many-to-many") %>%   # a window without flanking genes: NA
  distinct(context, reference, regulator, kind, defense_system, flanking) %>%
  filter(!regulator %in% controls$regulator | paste(regulator, defense_system) %in% paste(tested_pairs$regulator, tested_pairs$defense_system))   # a control: its tested system only
controls %>% print()

# Checks: every tested TF is picked up with its tested systems; island candidates not flagged in the Sheet are listed
missed = tested_pairs %>% anti_join(regulator_targets, by = c("regulator", "defense_system"))
assertthat::assert_that(nrow(missed) == 0, msg = paste0(
  "Well, tested TFs not picked up by the rules with their tested system (a product without a TF family or domain: note ",
  "it indirect_regulator in the islands Sheet if it is one):\n", paste(capture.output(print(missed)), collapse = "\n")))
unflagged = review %>% filter(candidate, context == "Island", !flagged, !indirect)
if (nrow(unflagged) > 0) { message("Island candidates by the rules, not flagged candidate_regulator in the Sheet:"); print(unflagged %>% select(window, Geneid, gene_name, product, distance_bp), n = 50) }
regulator_targets %>% distinct(context, kind, regulator) %>% count(context, kind)

# The same genes and the same random sets for every option (genes with a value in both kinds of sample)
set.seed(random_seed)
regulators = list()
for (s in sort(unique(regulator_targets$reference))){
  mats = map(expression, ~ clr_matrix(.x %>% filter(reference == s) %>% select(sample, Geneid, clr)))   # 00-utilities
  genes = reduce(map(mats, colnames), intersect)
  targets = regulator_targets %>% filter(reference == s, regulator %in% genes)
  background = setdiff(genes, defense$Geneid)   # non-defense genes: random sets
  bg_gc = gene_gc %>% filter(reference == s, Geneid %in% background, !is.na(gc))
  at_genes = bg_gc$Geneid[gc_decile(bg_gc$gc, bg_gc$gc) == at_profile_decile]   # AT-rich profile, as panel a and the vignettes
  for (g in unique(targets$regulator)){
    x = targets %>% filter(regulator == g)
    system_genes = defense %>% filter(defense_system %in% x$defense_system, Geneid %in% genes, Geneid != g)   # a control: its system without it
    systems = split(system_genes$Geneid, system_genes$defense_system)
    if (length(systems) == 0) next   # a control alone in its system: nothing to compare with
    flanking = setdiff(intersect(unique(x$flanking), genes), g)
    random_sets = map(lengths(systems), function(n) replicate(regulator_n_random_sets, sample(setdiff(background, g), n), simplify = FALSE))
    for (samples in sample_kinds) for (adjustment in regulator_adjustments){
      mat = adjust_matrix(mats[[samples]][, genes], adjustment, profiles(mats[[samples]][, genes], list(at_genes))[, 1])
      for (method in correlation_methods){
        regulators[[length(regulators) + 1]] = regulator_pair_correlations(mat, g, systems, flanking, random_sets, method) %>%   # 00-utilities
          left_join(x %>% distinct(defense_system, context, kind), by = "defense_system") %>%
          mutate(samples = samples, method = method, adjustment = adjustment, reference = s, regulator = g)
      }
    }
  }
}
regulators = bind_rows(regulators) %>%
  left_join(cds %>% select(regulator = Geneid, product), by = "regulator") %>%
  mutate(tested = regulator %in% tested$TF_locus_tag) %>%
  left_join(tested %>% distinct(regulator = TF_locus_tag, tested_TF = TF), by = "regulator") %>%
  mutate(tested_target = paste(regulator, defense_system) %in% paste(tested_pairs$regulator, tested_pairs$defense_system),
         positive_control = regulator %in% controls$regulator) %>%
  left_join(tested_pairs %>% select(regulator, defense_system, reporter_effect, reporter_q), by = c("regulator", "defense_system")) %>%
  relocate(samples, method, adjustment, context, reference, regulator, product, defense_system)

# Per regulator (median over its target systems, as figure-4-islands.R): system vs flanking genes and vs
# random gene sets, paired Wilcoxon (tests and figure: figure-4-islands.R)
per_regulator = regulators %>% group_by(samples, method, adjustment, context, regulator, tested) %>%
  summarize(across(c(abs_r_system, abs_r_flanking, abs_r_random), ~ median(.x, na.rm = TRUE)), .groups = "drop")
per_regulator %>% group_by(samples, method, adjustment, context) %>%
  summarize(n = n(), system = median(abs_r_system), flanking = median(abs_r_flanking, na.rm = TRUE), random = median(abs_r_random),
            tested = sum(tested), .groups = "drop")

# b. Example island: genes, positions, TUs and labels
example_genes = bona_fide_islands %>%
  filter(island_name == island_example) %>%
  select(reference, Geneid, gene_type, defense_system, note) %>%
  left_join(cds %>% select(Geneid, Start, End, Strand, gene_name, product), by = "Geneid") %>%   # End and Strand: the gene track of Figure 4C
  left_join(defense %>% select(Geneid, defense_annotation), by = "Geneid") %>%
  left_join(island_tus, by = "Geneid") %>%
  mutate(tu_id = coalesce(tu_id, Geneid),   # genes off the TU map: their own TU
         label = locus_label(defense_annotation, gene_name, product),   # 00-utilities
         label = ifelse(Geneid %in% tested$TF_locus_tag, paste0(label, "*"), label)) %>%   # * tested with the reporters
  arrange(Start)
example_genes

# Write the tables -----

# The windows themselves, one row each: the denominators of the Figure 4D claim (how many island cores and how many
# lone systems were scanned), which the candidate table cannot give, since it only holds the windows that have one
window_inventory = windows %>% distinct(context, reference, window) %>% arrange(context, reference, window)
tables = list(island_pairs = island_summary, regulators = regulators, island_genes = example_genes,
              windows = window_inventory)
write_tsv(review, file.path(dirname(islands_file), "review-regulator-candidates.tsv"))   # the rules, gene by gene
map_int(tables, nrow)
dir.create(dirname(islands_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, islands_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
