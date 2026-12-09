# The goal of this script is to find case studies (vignettes) of putative regulation of defense systems, by combining the
# condition responses of Picard-T with the gene sets that co-vary with defense systems (0-prep-gene-sets.R), and to check
# the salt response of defense systems in the iModulons compendia that include salt experiments.
#
# Picard-T: for each strain, growth phase and condition, the log2 fold change against LB 37 °C of each defense system
# (median CLR of its genes) and of each K-12 iModulon transferred to the strain (median CLR of its non-defense members,
# as in 0-prep-gene-sets.R), with a Welch t-test across the replicate runs. A vignette candidate is a defense system that
# responds to a condition and co-varies (0-prep-gene-sets.R) with a gene set that responds to the same condition in the
# same direction (figure-salt-vignettes.R).
#
# iModulons compendia (samples chosen from the iModulonDB sample table of the dataset): salt vs control samples
# of the same project (log2 fold change of each defense system, percentile among the log2 fold changes of the non-defense
# genes), and in S. albidoflavus the NaCl series (0 to 7% NaCl in MSG medium, 2 to 7% in ISP2 medium; Spearman
# correlation with the NaCl concentration). The genes most induced by salt in each contrast are reported to check the
# contrasts (osmotic stress genes expected).
#
# H-NS-mediated response (salt raises and M9 lowers defense systems in Picard-T; H-NS silences AT-rich, horizontally
# acquired DNA, and its repression responds to osmolarity): with the K-12 knockout log2 FC of 06-at-rich-silencing/hns-knockouts
# (0-prep-hns.R, sheet gene_fc), transferred to each Picard-T strain by gene name (names unique in the strain and in K-12):
#   - genome-wide similarity: Spearman rho between the log2 FC of the genes in a condition (vs LB 37 °C) and in each
#     knockout (H-NS knockouts, and the Fis, Hfq and IHF knockouts as controls), all genes and AT-rich genes; positive in
#     salt and negative in M9 if both conditions move H-NS silencing, and not in the control knockouts
#   - H-NS markers: the H-NS signature (genes derepressed in both H-NS knockouts), a control signature (genes up in the
#     Fis knockout), the hns and stpA genes themselves, and leuO (an H-NS antagonist: induced, it relieves silencing
#     without H-NS itself changing)
#   - defense systems: log2 FC in each condition against the system's GC content (percentile in its genome) and, for the
#     systems whose genes have K-12 names, the system's log2 FC in the H-NS knockout
#   - GC content deciles: median log2 FC of the genes of each decile, in each Picard-T condition and iModulons salt contrast
#     (as Figure 11a for the knockouts)
#
# Output: 06-at-rich-silencing/salt/main-03jn-salt.xlsx, one sheet per table, read by figure-salt-vignettes.R
#   picard_systems       : defense system log2 FC per strain, phase and condition (vs LB 37 °C), with its percentile among
#                          the log2 FC of all non-defense genes and of those of the same GC content decile
#   picard_sets          : gene set log2 FC per strain, phase and condition (vs LB 37 °C); K-12 iModulons (set_id of the
#                          GENE-SETS.xlsx) and GC content deciles (set_id -1 = AT-rich to -10)
#   salt_systems         : defense system response to salt in the iModulons compendia
#   salt_series_profiles : S. albidoflavus NaCl series, CLR of each defense system and of the salt-responsive genes
#   salt_top_genes       : the 10 genes most induced by salt in each compendium contrast (sanity check)
#   hns_similarity       : Picard-T, per strain, phase and condition, Spearman rho between the genes' log2 FC and their K-12
#                          knockout log2 FC (all genes, AT-rich genes)
#   hns_markers          : Picard-T, log2 FC of the H-NS signature, the control signature, hns, stpA and leuO per strain,
#                          phase and condition, with the percentile among the genes
#   hns_signature_genes  : the genes of each signature, with the K-12 knockout log2 FC that put them there (which genes
#                          fall under the H-NS signature is decided by the knockouts, not by the Picard-T data)
#   gc_decile_response   : median log2 FC of the non-defense genes per GC decile, Picard-T conditions and iModulons salt
#                          contrasts

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

# Picard-T
transcripto_table = picardt_runs_table
curation = read_curated(ss = suppl_table_2_ss, sheet = "Pangenome-based curation") %>%
  select(run_accession, reference = cluster_strain, qc_level)
qc_levels = c("good", "okay")

# Medium codes of the run names (B{strain}-M{medium}-R{replicate}-{phase}): medium_dict of 00-utilities
media = medium_dict
reference_medium = "LB 37°C"

# Shared inputs (01-data-preprocessing)

# iModulons

hns_file = paste0(tables_dir, "main-03ilm-hns-knockouts.xlsx")   # 0-prep-hns.R, sheet gene_fc

vignettes_file = paste0(tables_dir, "main-03jn-salt.xlsx")   # output: one sheet per table

# Salt experiments: salt and control conditions of the iModulonDB sample tables ({dataset}/sample_table.csv, column
# condition); control samples are kept only from the projects of the salt samples. E. coli PRECISE-1K (NaCl samples
# without an unsalted control in the same study) and S. enterica (single NaCl shock samples) are left out. In
# S. albidoflavus, the salinity projects have no 0% NaCl samples (the "control" samples belong to other projects), so the
# MSG contrast is 7% vs 1% NaCl and the series start at 1% (MSG) and 2% (ISP2).
salt_contrasts = tribble(
  ~reference,      ~contrast,                          ~salt,              ~control,
  "paeruginosa",   "M9 glucose + AA, NaCl vs none",    "M9glucAA_NaCl",    "M9glucAA_wt",
  "paeruginosa",   "R10 LB, NaCl vs none",             "R10LB_NaCl",       "R10LB_wt",
  "synechococcus", "300 mM vs 0 mM NaCl",              "WT_300mM_NaCl",    "WT_0mM_NaCl",
  "streptomyces",  "MSG, 7% vs 1% NaCl",               "MSG 7% NaCl",      "MSG 1%NaCl",   # no 0% NaCl in the "Salinity MSG" project
)
salt_series = tribble(   # NaCl concentration (%) of each condition, within one medium and project ("Salinity MSG", "Salinity ISP2"; neither has a 0% NaCl condition)
  ~reference,     ~contrast,            ~condition,      ~nacl_percent,
  "streptomyces", "MSG, NaCl series",   "MSG 1%NaCl",    1,
  "streptomyces", "MSG, NaCl series",   "MSG 2%NaCl",    2,
  "streptomyces", "MSG, NaCl series",   "MSG 3% NaCl",   3,
  "streptomyces", "MSG, NaCl series",   "MSG 5% NaCl",   5,
  "streptomyces", "MSG, NaCl series",   "MSG 7% NaCl",   7,
  "streptomyces", "ISP2, NaCl series",  "ISP2 2% NaCl",  2,
  "streptomyces", "ISP2, NaCl series",  "ISP2 3% NaCl",  3,
  "streptomyces", "ISP2, NaCl series",  "ISP2 5% NaCl",  5,
  "streptomyces", "ISP2, NaCl series",  "ISP2 7% NaCl",  7,
)

min_set_size = 3
n_top_genes = 10
at_deciles = c(1, 2)   # AT-rich genes, as in 0-prep-hns.R

# H-NS markers from the K-12 knockouts (0-prep-hns.R)
hns_contrasts = c("delta-hns", "delta-stpA delta-hns")   # H-NS signature: derepressed in both
control_contrast = "delta-fis (control)"                 # control signature: up without Fis (a global regulator that does not silence AT-rich DNA)
signature_min_log2fc = 1                                 # two-fold


welch_p = function(x, y) tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)   # NA when both groups are constant

samples_of = function(reference, conditions, salt){
  # Samples of the given conditions (sample -> condition) in the iModulonDB sample table (first column = sample id),
  # restricted to the projects of the salt samples
  meta = read_csv(paste0(data_dir, imodulons_dataset_dict[reference], "/sample_table.csv"), col_types = cols(.default = "c"), name_repair = "unique_quiet", show_col_types = FALSE)
  meta = tibble(id = meta[[1]], condition = meta$condition, project = meta$project)   # by position: some tables also have columns "sample" or "sample_id"
  meta %>%
    filter(condition %in% conditions, project %in% project[condition %in% salt]) %>%
    select(id, condition) %>%
    deframe()
}

# Load input data -----

picard = read_tsv(transcripto_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE) %>%
  inner_join(curation %>% filter(qc_level %in% qc_levels) %>% select(-qc_level), by = c("reference", "run_accession"))
picard_defense = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c")
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T")
gff = read_tsv(gff_table, show_col_types = FALSE) %>% filter(!is.na(im_gene_id))
membership = read_tsv(membership_table, show_col_types = FALSE) %>% transmute(reference, set_id = as.integer(iModulon), Geneid = Geneim)
k12_sets = membership %>% filter(reference == "ecoli") %>%
  inner_join(gff %>% filter(reference == "ecoli") %>% select(Geneid = im_gene_id, gene_name), by = "Geneid") %>%
  filter(!is.na(gene_name)) %>% distinct(set_id, gene_name)

k12_fc = read_result_table(hns_file, "gene_fc") %>% filter(!is.na(gene_name)) %>% add_count(gene_name) %>% filter(n == 1) %>% select(-n)   # names unique in K-12
knockout_contrasts = setdiff(names(k12_fc), c("Geneid", "gene_name", "gc", "gc_decile", "defense_system"))
signatures = list(
  "H-NS signature" = k12_fc %>% filter(is.na(defense_system), if_all(all_of(hns_contrasts), ~ .x >= signature_min_log2fc)) %>% pull(gene_name),
  "Fis signature (control)" = k12_fc %>% filter(is.na(defense_system), .data[[control_contrast]] >= signature_min_log2fc) %>% pull(gene_name),
  "hns" = "hns", "stpA" = "stpA", "leuO" = "leuO")   # leuO: H-NS antagonist, an alternative route to de-repression
map_int(signatures, length)

# Which genes a signature is made of, with the fold changes that put them there
signature_genes = imap_dfr(signatures[c("H-NS signature", "Fis signature (control)")], function(genes, label)
  k12_fc %>% filter(gene_name %in% genes) %>%
    transmute(signature = label, gene_name, Geneid, gc, gc_decile, across(all_of(c(hns_contrasts, control_contrast))))) %>%
  arrange(signature, desc(.data[[hns_contrasts[1]]]))
signature_genes %>% count(signature, name = "genes") %>% print()
signature_genes %>% filter(signature == "H-NS signature") %>% slice_head(n = n_top_genes) %>% print(width = 200)

# Picard-T condition responses -----

picard_systems = list(); picard_sets = list(); system_info = list(); hns_similarity = list(); hns_markers = list(); gc_response = list()
for (strain in sort(unique(gene_gc$genome))){
  info = gene_gc %>% filter(genome == strain)
  mat = clr_matrix(picard %>% filter(reference == strain), sample_col = "run_accession", drop_constant = FALSE)
  if (nrow(mat) == 0) next
  strain_defense = picard_defense %>% filter(reference == strain, Geneid %in% colnames(mat))
  systems = split(strain_defense$Geneid, strain_defense$defense_system)
  names_unique = info %>% filter(!is.na(gene_name)) %>% group_by(gene_name) %>% filter(n() == 1) %>% ungroup()
  k12 = k12_sets %>% inner_join(names_unique, by = "gene_name") %>% filter(Geneid %in% colnames(mat), !Geneid %in% strain_defense$Geneid)
  sets = split(k12$Geneid, k12$set_id)
  sets = sets[lengths(sets) >= min_set_size]
  # GC content deciles of the non-defense CDS as gene sets (ids -1 = AT-rich to -10 = GC-rich), as in 0-prep-gene-sets.R
  cds = info %>%
    filter(Geneid %in% colnames(mat), !Geneid %in% strain_defense$Geneid) %>%
    arrange(Geneid) %>%
    mutate(decile = -as.integer(gc_decile(gc, gc)))   # 00-utilities: decile among the non-defense genes (1 = AT-rich)
  sets = c(sets, split(cds$Geneid, cds$decile))

  run_medium = unname(media[str_split_i(rownames(mat), "-", 2)])
  run_phase = str_extract(rownames(mat), "[^-]+$")
  # gene-level log2 FC of the non-defense genes, for the percentile of a system's log2 FC among all genes and among the
  # genes of its GC decile (AT-rich genes respond together, e.g. in salt at stationary phase)
  background = colnames(mat)[!colnames(mat) %in% strain_defense$Geneid & colnames(mat) %in% info$Geneid]
  bg_gc = info$gc[match(background, info$Geneid)]
  bg_bin = gc_decile(bg_gc, bg_gc)   # 00-utilities
  sys_bin = map_dbl(systems, ~ gc_decile(median(info$gc[info$Geneid %in% .x]), bg_gc))

  contrasts = expand_grid(phase = sort(unique(run_phase)), condition = setdiff(unique(media), reference_medium)) %>%
    mutate(test_runs = map2(phase, condition, ~ which(run_medium %in% .y & run_phase == .x)),
           ref_runs = map(phase, ~ which(run_medium %in% reference_medium & run_phase == .x))) %>%
    filter(lengths(test_runs) >= 2, lengths(ref_runs) >= 2)
  respond = function(prof) contrasts %>%
    mutate(n_condition = lengths(test_runs), n_reference = lengths(ref_runs),
           log2fc = map2_dbl(test_runs, ref_runs, ~ mean(prof[.x]) - mean(prof[.y])),
           p = map2_dbl(test_runs, ref_runs, ~ welch_p(prof[.x], prof[.y])))
  sys_prof = profiles(mat, systems)
  picard_systems[[strain]] = imap_dfr(systems, function(g, s) respond(sys_prof[, s]) %>%
    mutate(genome = strain, defense_system = s,
           gene_fc = map2(test_runs, ref_runs, ~ colMeans(mat[.x, background, drop = FALSE]) - colMeans(mat[.y, background, drop = FALSE])),
           percentile = map2_dbl(gene_fc, log2fc, ~ percentile_of(.y, .x)),
           gc_matched_percentile = map2_dbl(gene_fc, log2fc, ~ percentile_of(.y, .x[bg_bin == sys_bin[s]]))))
  set_prof = profiles(mat, sets)
  picard_sets[[strain]] = map_dfr(names(sets), ~ respond(set_prof[, .x]) %>% mutate(genome = strain, set_id = as.integer(.x)))

  # H-NS-mediated response: gene log2 FC of each contrast vs the K-12 knockout log2 FC (transferred by gene name)
  contrast_fc = map2(contrasts$test_runs, contrasts$ref_runs, ~ colMeans(mat[.x, background, drop = FALSE]) - colMeans(mat[.y, background, drop = FALSE]))
  named = names_unique %>% filter(Geneid %in% background) %>% inner_join(k12_fc %>% select(gene_name, all_of(knockout_contrasts)), by = "gene_name")
  at_genes = cds$Geneid[cds$decile %in% -at_deciles]
  hns_similarity[[strain]] = map_dfr(seq_len(nrow(contrasts)), function(k) map_dfr(knockout_contrasts, function(ko){
    x = contrast_fc[[k]][named$Geneid]; y = named[[ko]]; at = named$Geneid %in% at_genes
    tibble(genome = strain, phase = contrasts$phase[k], condition = contrasts$condition[k], knockout = ko,
           genes = c("all genes", "AT-rich genes"), n_genes = c(length(x), sum(at)),
           rho = c(cor(x, y, method = "spearman"), cor(x[at], y[at], method = "spearman")))
  }))
  marker_ids = map(signatures, ~ names_unique$Geneid[names_unique$gene_name %in% .x & names_unique$Geneid %in% colnames(mat) & !names_unique$Geneid %in% strain_defense$Geneid])
  marker_ids = marker_ids[lengths(marker_ids) > 0]
  marker_prof = profiles(mat, marker_ids)
  hns_markers[[strain]] = imap_dfr(marker_ids, function(ids, m) respond(marker_prof[, m]) %>%
    mutate(genome = strain, marker = m, n_genes = length(ids),
           percentile = map2_dbl(seq_len(n()), log2fc, ~ percentile_of(.y, contrast_fc[[.x]]))))
  # GC deciles: median log2 FC of the non-defense genes of each decile (decile 1 = AT-rich)
  gc_response[[strain]] = map_dfr(seq_len(nrow(contrasts)), function(k) tibble(Geneid = names(contrast_fc[[k]]), log2fc = contrast_fc[[k]]) %>%
    inner_join(cds %>% transmute(Geneid, gc, gc_decile = -decile), by = "Geneid") %>%
    group_by(gc_decile) %>% summarize(gc_median = median(gc), log2fc = median(log2fc), .groups = "drop") %>%
    mutate(dataset = "Picard-T", genome = strain, contrast = paste(contrasts$condition[k], "vs", reference_medium), phase = contrasts$phase[k], condition = contrasts$condition[k]))
  # defense systems: GC content (percentile among the non-defense genes) and K-12 H-NS knockout log2 FC of their named genes
  system_info[[strain]] = imap_dfr(systems, function(g, s){
    sys_named = info %>% filter(Geneid %in% g, !is.na(gene_name)) %>% inner_join(k12_fc %>% select(gene_name, ko = all_of(hns_contrasts[1])), by = "gene_name")
    tibble(genome = strain, defense_system = s, gc = median(info$gc[info$Geneid %in% g]),
           gc_percentile = percentile_of(median(info$gc[info$Geneid %in% g]), bg_gc),
           n_named_genes = nrow(sys_named), hns_log2fc = if (nrow(sys_named) > 0) median(sys_named$ko) else NA_real_)
  })
  message(sprintf("  Picard-T %s: %d defense systems, %d gene sets", strain, length(systems), length(sets)))
}

columns = c("genome", "phase", "condition", "n_condition", "n_reference", "log2fc", "p")
picard_systems = bind_rows(picard_systems) %>%
  select(genome, defense_system, all_of(columns[-1]), percentile, gc_matched_percentile) %>%
  left_join(picard_defense %>% distinct(genome = reference, defense_system, defense_type), by = c("genome", "defense_system")) %>%
  left_join(bind_rows(system_info), by = c("genome", "defense_system")) %>%
  arrange(genome, defense_system, phase, condition)
picard_sets = bind_rows(picard_sets) %>% select(genome, set_id, all_of(columns[-1])) %>% arrange(genome, set_id, phase, condition)
hns_similarity = bind_rows(hns_similarity)
hns_markers = bind_rows(hns_markers) %>% select(genome, marker, n_genes, all_of(columns[-1]), percentile)

# Salt and M9 move the H-NS signature in opposite directions? (median across strains)
hns_similarity %>% filter(genes == "all genes") %>% group_by(phase, condition, knockout) %>%
  summarize(n_strains = n(), median_rho = median(rho), .groups = "drop") %>% spread(knockout, median_rho) %>% print(n = 30)
hns_markers %>% group_by(marker, phase, condition) %>% summarize(median_log2fc = median(log2fc), median_percentile = median(percentile), .groups = "drop") %>% print(n = 50)

# iModulons compendia: salt -----

expression = read_tsv(imodulons_transcripto_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE)
imod_defense = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
  distinct(reference, Geneid = imodulons_gene_Id, defense_system, defense_type)
products = gff %>% distinct(reference, Geneid = im_gene_id, .keep_all = TRUE) %>% select(reference, Geneid, gene_name, product = gene_product)
imod_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "iModulons") %>% select(reference = genome, Geneid, gc)

salt_systems = list(); salt_top = list(); salt_profiles = list()
for (k in seq_len(nrow(salt_contrasts))){
  x = salt_contrasts[k, ]
  samples = samples_of(x$reference, c(x$salt, x$control), x$salt)
  mat = clr_matrix(expression %>% filter(reference == x$reference, run_accession %in% names(samples)), sample_col = "run_accession", drop_constant = FALSE)
  is_salt = samples[rownames(mat)] == x$salt
  if (sum(is_salt) == 0 || sum(!is_salt) == 0){   # a log2 FC needs both groups
    warning(sprintf("%s %s: %d salt vs %d control samples, skipped (check the condition names and projects in sample_table.csv)", x$reference, x$contrast, sum(is_salt), sum(!is_salt)))
    next
  }
  gene_fc = colMeans(mat[is_salt, , drop = FALSE]) - colMeans(mat[!is_salt, , drop = FALSE])
  ref_defense = imod_defense %>% filter(reference == x$reference, Geneid %in% colnames(mat))
  background = gene_fc[!names(gene_fc) %in% ref_defense$Geneid]
  systems = ref_defense %>% group_by(defense_system, defense_type) %>% summarize(genes = list(Geneid), .groups = "drop")
  sys_prof = profiles(mat, set_names(systems$genes, systems$defense_system))
  salt_systems[[length(salt_systems) + 1]] = systems %>%
    transmute(reference = x$reference, contrast = x$contrast, defense_system, defense_type,
              n_salt_or_samples = sum(is_salt), n_control_or_levels = sum(!is_salt), statistic = "log2 FC",
              value = map_dbl(defense_system, ~ mean(sys_prof[is_salt, .x]) - mean(sys_prof[!is_salt, .x])),
              percentile = percentile_of(value, background),
              p = map_dbl(defense_system, ~ welch_p(sys_prof[is_salt, .x], sys_prof[!is_salt, .x])))
  top = order(-gene_fc)[seq_len(n_top_genes)]
  salt_top[[length(salt_top) + 1]] = tibble(reference = x$reference, contrast = x$contrast, Geneid = names(gene_fc)[top], value = gene_fc[top])
  # GC deciles of the non-defense genes: median log2 FC (decile 1 = AT-rich)
  bg_gc = imod_gc %>% filter(reference == x$reference, Geneid %in% names(background)) %>% mutate(gc_decile = ntile(gc, n_gc_bins))
  gc_response[[length(gc_response) + 1]] = bg_gc %>% mutate(log2fc = background[Geneid]) %>%
    group_by(gc_decile) %>% summarize(gc_median = median(gc), log2fc = median(log2fc), .groups = "drop") %>%
    mutate(dataset = "iModulons", genome = x$reference, contrast = x$contrast, phase = NA_character_, condition = "salt")
  message(sprintf("  %s %s: %d salt vs %d control samples, %d defense systems", x$reference, x$contrast, sum(is_salt), sum(!is_salt), nrow(systems)))
}

for (series in split(salt_series, salt_series$contrast)){
  x = series[1, ]
  dose = deframe(series %>% select(condition, nacl_percent))
  samples = samples_of(x$reference, names(dose), names(dose)[dose > 0])
  mat = clr_matrix(expression %>% filter(reference == x$reference, run_accession %in% names(samples)), sample_col = "run_accession")
  nacl = unname(dose[samples[rownames(mat)]])
  gene_rho = cor(nacl, mat, method = "spearman")[1, ]
  ref_defense = imod_defense %>% filter(reference == x$reference, Geneid %in% colnames(mat))
  background = gene_rho[!names(gene_rho) %in% ref_defense$Geneid]
  systems = ref_defense %>% group_by(defense_system, defense_type) %>% summarize(genes = list(Geneid), .groups = "drop")
  sys_prof = profiles(mat, set_names(systems$genes, systems$defense_system))
  tests = map(systems$defense_system, ~ cor.test(nacl, sys_prof[, .x], method = "spearman", exact = FALSE))
  salt_systems[[length(salt_systems) + 1]] = systems %>%
    transmute(reference = x$reference, contrast = x$contrast, defense_system, defense_type,
              n_salt_or_samples = length(nacl), n_control_or_levels = n_distinct(nacl), statistic = "Spearman rho with NaCl",
              value = map_dbl(tests, ~ unname(.x$estimate)), percentile = percentile_of(value, background),
              p = map_dbl(tests, ~ .x$p.value))
  top = order(-gene_rho)[seq_len(n_top_genes)]
  salt_top[[length(salt_top) + 1]] = tibble(reference = x$reference, contrast = x$contrast, Geneid = names(gene_rho)[top], value = gene_rho[top])
  # per-sample profiles for display: defense systems, and the salt-responsive genes (the most induced, positive control)
  groups = c(set_names(systems$genes, systems$defense_system), list("salt-responsive genes" = names(gene_rho)[top]))
  salt_profiles[[length(salt_profiles) + 1]] = as_tibble(profiles(mat, groups)) %>%
    mutate(reference = x$reference, contrast = x$contrast, run_accession = rownames(mat), nacl_percent = nacl) %>%
    pivot_longer(names(groups), names_to = "profile", values_to = "clr")
  message(sprintf("  %s %s: %d samples, NaCl %s", x$reference, x$contrast, length(nacl), paste(sort(unique(nacl)), collapse = ",")))
}

salt_systems = bind_rows(salt_systems) %>%
  left_join(imod_defense %>% inner_join(imod_gc, by = c("reference", "Geneid")) %>% group_by(reference, defense_system) %>% summarize(gc = median(gc), .groups = "drop"),
            by = c("reference", "defense_system")) %>%
  mutate(gc_percentile = map2_dbl(reference, gc, ~ percentile_of(.y, imod_gc$gc[imod_gc$reference == .x & !imod_gc$Geneid %in% imod_defense$Geneid])))
gc_response = bind_rows(gc_response) %>% select(dataset, genome, contrast, phase, condition, gc_decile, gc_median, log2fc)
salt_top = bind_rows(salt_top) %>% left_join(products, by = c("reference", "Geneid"))
salt_profiles = bind_rows(salt_profiles) %>%
  select(reference, contrast, run_accession, nacl_percent, profile, clr) %>%
  left_join(imod_defense %>% distinct(profile = defense_system, defense_type), by = "profile")

# Write the tables -----

tables = list(picard_systems = picard_systems, picard_sets = picard_sets, salt_series_profiles = salt_profiles,
              salt_systems = salt_systems, salt_top_genes = salt_top, hns_similarity = hns_similarity, hns_markers = hns_markers,
              hns_signature_genes = signature_genes,
              gc_decile_response = gc_response)
map_int(tables, nrow)
dir.create(dirname(vignettes_file), showWarnings = FALSE)
write_result_tables(tables, vignettes_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
