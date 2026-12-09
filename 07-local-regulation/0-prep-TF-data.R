# The goal of this script is to prepare the input tables for the TF reporter figures (promoter baseline, ECOR-46
# composite, prediction correlation) from the characterization data and the Picard-T RNA-seq. One sheet per table is
# written to tf_reporter_file (results/07-local-regulation/main-04efgh-tf-reporter.xlsx, 00-utilities), read by
# 0-prep-islands.R and figure-4-tf-reporter.R. Nothing is written back to the Sheet: the computed columns of the
# "Constructs" tab of Supplementary Table 4 are carried over by hand, from the constructs table written here.
#
# Sheets:
#   constructs      : 14 constructs (island, promoter, TF, pCW, cis/trans = TF in the TU of its targets, co-expression prior)
#   stationary      : per-well stationary GFP/OD and mScarlet/OD, averaged over the last three cycles
#   effects         : per-construct log2(+aTc/-aTc) with 3 biological replicates (LB, stationary), q-values (BH)
#   baseline        : per-promoter log2(medium/LB) in the -aTc wells (stationary; 3 biological replicates per construct,
#                     pooled over the constructs of a promoter tested with two TFs)
#   kinetics_ecor46 : time series for the 4 ECOR-46 constructs in LB (mean +/- s.d. of GFP/OD per cycle and condition)
#   ecor46_locus    : ECOR-46 Dnd/Dpt island gene track (gene, strand, start, end, product, role)
#   ecor46_corr     : per-gene co-expression of AgrB and AlpA with the island genes (Picard-T CLR, the option below)
#   tf_expression   : native expression of each tested TF across the Picard-T conditions, DESeq2 (the paper's DE, as
#                     Figure 3g): log2 FC of each medium vs LB 37°C within a growth phase, and overnight vs exponential
#   coexpression_options : the co-expression prior of each construct for every option (samples, method, adjustment)
#   ecor46_corr_options  : ecor46_corr for every option
#
# Co-expression is computed for every option (00-utilities: Pearson / Spearman, across conditions / runs; raw and AT
# adjusted, adjustment_levels); constructs, effects and ecor46_corr (Figure 4D, G) carry one: display_samples (conditions: runs averaged
# per condition, so that replicate runs do not count as independent samples), coexpression_method and
# coexpression_adjustment (AT adjusted, as the rest of Figure 4). The samples are those of every other analysis (00-utilities
# picardt_expression: QC-passed runs, 01-picardt-correlations.R).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(readxl)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

caw_dir = paste0(revisions_dir, "07-local-regulation/CAW_for_Lucas/")
per_well_file = paste0(caw_dir, "CAW_stationary_summary_per_well.csv")
by_construct_file = paste0(caw_dir, "CAW_stationary_summary_by_construct.csv")
kinetics_file = paste0(caw_dir, "CAW_kinetics_full_timeseries.csv")
promoter_positions_file = paste0(caw_dir, "CAW_promoter_positions_EXACT.csv")

# Picard-T
tu_table = paste0(tu_results_dir, "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")   # OpDetect TUs (01-run-opdetect.py)

coexpression_method = figure4_method           # co-expression prior and ecor46_corr (Figure 4d, g), as panels 4a-c
coexpression_adjustment = figure4_adjustment   # (00-utilities: Spearman, AT adjusted); samples: display_samples
coexpression_adjustments = adjustment_levels   # computed (coexpression_options; 00-utilities): raw, AT adjusted

# The 14 constructs (characterization report, Table 1), from Supplementary Table 4 (tab "Constructs", its first six
# columns, curated by hand): pCW, strain, tested promoter, TF name and locus tag, and target_loci, the locus tags of the
# defense system driven by the tested promoter (semicolon separated). The other columns of the tab are this script's
# output, carried over by hand from the constructs table it writes, and are not read. The co-expression prior is the r
# of the TF with the system, the median CLR of these genes (system level, as from Figure 3), tested for significance (BH
# across constructs)
constructs_meta = read_curated(ss = suppl_table_4_ss, sheet = "Constructs", col_types = "c") %>%
  select(pCW, strain, promoter, TF, TF_locus_tag, target_loci)
assertthat::assert_that(nrow(constructs_meta) == 14, !any(duplicated(constructs_meta$pCW)), !any(is.na(constructs_meta)),
                        msg = "Well, the Constructs tab of Supplementary Table 4 does not hold the 14 constructs")

# ECOR-46 Dnd/Dpt island definition (bp window on contig_2)
ecor46_contig = "contig_2"
ecor46_start = 410000
ecor46_end = 436000
ecor46_constructs = constructs_meta %>% filter(strain == "ECOR-46")   # the tested TFs and systems of the panel (others: neutral)
ecor46_targets = unique(str_trim(unlist(str_split(ecor46_constructs$target_loci, ";"))))
ecor46_roles = c(set_names(rep("defense", length(ecor46_targets)), ecor46_targets),
                 set_names(rep("TF (tested)", n_distinct(ecor46_constructs$TF_locus_tag)), unique(ecor46_constructs$TF_locus_tag)))

# cis = the TF is in the same TU as a target of the promoter (first CDS downstream or target_loci): its co-expression
# with the targets then reflects co-transcription, not regulation; trans = otherwise

bakta_genes = function(gff_path){
  # CDS of a Bakta GFF3 with locus tag, coordinates, strand, gene name and product
  lines = readLines(gff_path, warn = FALSE)
  fasta = which(str_starts(lines, "##FASTA"))
  if (length(fasta) > 0) lines = lines[seq_len(fasta[1] - 1)]
  tibble(line = lines) %>%
    filter(!str_starts(line, "#"), line != "") %>%
    separate(line, into = c("contig", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"),
             sep = "\t", fill = "right", convert = FALSE) %>%
    filter(feature == "CDS") %>%
    mutate(start = as.integer(start), end = as.integer(end),
           Geneid = str_match(attributes, "locus_tag=([^;]+)")[, 2],
           gene_name = replace_na(str_match(attributes, "gene=([^;]+)")[, 2], ""),
           product = str_replace_all(replace_na(str_match(attributes, "product=([^;]+)")[, 2], ""), "%2C", ",")) %>%
    select(Geneid, contig, start, end, strand, gene_name, product)
}

first_target = function(genes, promoter){
  # First CDS driven by the promoter: on the same strand, closest to the promoter window, downstream of it
  # Nothing returned when no same-strand CDS is downstream of the promoter in the GFF
  if (promoter$promoter_strand == "+"){
    genes %>% filter(strand == "+", start >= promoter$promoter_end) %>% arrange(start) %>% slice(1)
  } else {
    genes %>% filter(strand == "-", end <= promoter$promoter_start) %>% arrange(desc(end)) %>% slice(1)
  }
}

# Load the plate reader data -----

per_well = read_csv(per_well_file, show_col_types = FALSE) %>% dplyr::rename(GFP_OD = GFPOD, mScarlet_OD = mScarletOD)
promoter_positions = read_csv(promoter_positions_file, show_col_types = FALSE) %>%
  dplyr::rename(promoter_start = genome_start, promoter_end = genome_end, promoter_strand = strand)
kinetics = read_csv(kinetics_file, show_col_types = FALSE) %>% dplyr::rename(GFP_OD = GFPOD, mScarlet_OD = mScarletOD)

# One biological replicate (rep) = three wells averaged first
per_rep = per_well %>%
  group_by(island, promoter, TF, pcw, medium, condition, rep) %>%
  summarize(GFP_OD = mean(GFP_OD), mScarlet_OD = mean(mScarlet_OD), n_wells = n_distinct(well), .groups = "drop")

# Picard-T CLR across conditions, one matrix per strain -----

strains = unique(constructs_meta$strain)
expression = map(set_names(sample_kinds), ~ picardt_expression(.x) %>% filter(reference %in% strains))   # 00-utilities
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T") %>% select(genome, Geneid, gc)   # AT adjustment
defense_ids = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c")$Geneid

# Per kind of sample and strain: CLR matrix (samples x genes, NA/zero-variance genes removed: 00-utilities clr_matrix);
# adjusted per option in coexpression_test
clr_samples = map(expression, function(x) map(set_names(strains), ~ clr_matrix(x %>% filter(reference == .x) %>% select(sample, Geneid, clr))))
for (s in strains) message(sprintf("  %s: %d conditions, %d runs, %d genes with variance", s, nrow(clr_samples$conditions[[s]]),
                                   nrow(clr_samples$runs[[s]]), ncol(clr_samples$conditions[[s]])))
option_matrix = function(samples, strain, adjustment){
  # the strain's matrix after the adjustment (AT-rich profile: 00-utilities at_rich_genes, as Figure 3 and panel a)
  m = clr_samples[[samples]][[strain]]
  at = profiles(m, list(at_rich_genes(gene_gc %>% filter(genome == strain), colnames(m), defense_ids)))[, 1]
  adjust_matrix(m, adjustment, at)   # 00-utilities
}

coexpression_test = function(strain, tf_locus, target_loci, samples = display_samples, method = coexpression_method,
                             adjustment = coexpression_adjustment){
  # r between the TF and the system (median CLR of the target genes, 00-utilities profiles), across the samples of the
  # strain. Degrees of freedom n - 2, one less when AT adjusted (partial correlation on the AT-rich profile), for the
  # t-test and the standard error. lo / hi = r +/- 1 standard error (Fisher z, ~68% interval, on the
  # scale of the +/- sd of the reporter effects; Spearman: variance 1.06 / (df - 1), Fieller et al. 1957). Across runs,
  # replicate runs count as independent samples (anti-conservative, as the preprint). The TF itself is not used as a target
  m = option_matrix(samples, strain, adjustment)
  loci = setdiff(intersect(str_trim(str_split(target_loci, ";")[[1]]), colnames(m)), tf_locus)
  out = tibble(n_target_loci_used = length(loci), n_conditions = nrow(m), coexpression_r = NA_real_,
               coexpression_r_lo = NA_real_, coexpression_r_hi = NA_real_, coexpression_p = NA_real_)
  if (!tf_locus %in% colnames(m) || length(loci) == 0) return(out)
  test = partial_corr_test(m[, tf_locus], profiles(m, list(loci))[, 1], method,   # 00-utilities
                           n_covariates = if (adjustment == "AT adjusted") 1 else 0)
  out %>% mutate(coexpression_r = test$corr, coexpression_r_lo = test$corr_lo,
                 coexpression_r_hi = test$corr_hi, coexpression_p = test$p)
}

# OpDetect TUs: TU of each gene, "strain Geneid" -> tu_id -----

gene_tu = read_tsv(tu_table, show_col_types = FALSE) %>%
  filter(reference %in% strains) %>%
  select(reference, tu_id, genes) %>%
  separate_rows(genes, sep = ",") %>%
  with(setNames(tu_id, paste(reference, genes)))

# constructs sheet -----

# TF coordinates from the Bakta GFFs
tf_positions = unique(constructs_meta$strain) %>%
  map_dfr(~ bakta_genes(paste0(genome_dir, .x, "/", .x, "-bakta/", .x, ".gff3")) %>% mutate(strain = .x))

# Target locus tag = first CDS driven by each tested promoter (per strain, same strand, closest downstream)
targets = promoter_positions %>%
  dplyr::rename(strain = island) %>%
  mutate(pmap_dfr(list(s = strain, ps = promoter_start, pe = promoter_end, pstr = promoter_strand),
                  function(s, ps, pe, pstr){
                    t = first_target(tf_positions %>% dplyr::filter(strain == s),
                                     list(promoter_start = ps, promoter_end = pe, promoter_strand = pstr))
                    tibble(target_locus_tag = t$Geneid, target_name = t$gene_name, target_product = t$product)
                  }))

constructs = constructs_meta %>%
  left_join(tf_positions %>% dplyr::rename(TF_locus_tag = Geneid, TF_contig = contig,
                                           TF_start = start, TF_end = end, TF_strand = strand) %>%
              select(-gene_name, -product, -strain),
            by = "TF_locus_tag") %>%
  left_join(targets %>% select(strain, promoter, promoter_start, promoter_end, promoter_strand,
                               target_locus_tag, target_name, target_product),
            by = c("strain", "promoter")) %>%
  mutate(gap_bp = pmax(0, promoter_start - TF_end, TF_start - promoter_end),
         TF_tu = gene_tu[paste(strain, TF_locus_tag)],
         target_tus = pmap_chr(list(strain, target_locus_tag, target_loci), function(s, first, loci) {
           genes = unique(c(first, str_trim(str_split(loci, ";")[[1]])))
           paste(sort(unique(na.omit(gene_tu[paste(s, genes[genes != ""])]))), collapse = ";")
         }),
         cis_trans = case_when(is.na(TF_tu) ~ NA_character_,
                               map2_lgl(TF_tu, target_tus, ~ .x %in% str_split(.y, ";")[[1]]) ~ "cis",
                               .default = "trans"),
         n_target_loci = map_int(str_split(target_loci, ";"), ~ sum(str_trim(.x) != "")),
         prior = pmap(list(strain, TF_locus_tag, target_loci), coexpression_test)) %>%
  unnest(prior) %>%
  mutate(coexpression_q = p.adjust(coexpression_p, method = "BH"),
         prediction = case_when(is.na(coexpression_q) ~ NA_character_,
                                coexpression_q < 0.05 & coexpression_r > 0 ~ "activate",
                                coexpression_q < 0.05 & coexpression_r < 0 ~ "repress",
                                .default = "unclear"))

# Checks on the hand-filled target loci: empty rows, and loci missing from the strain's expression matrix (wrong tag,
# other strain, or filtered out for NA / zero variance; the TF itself is skipped as self-correlation)
constructs %>% filter(n_target_loci == 0) %>% pull(pCW) %>%
  { if (length(.) > 0) warning(sprintf("target_loci empty for %s: coexpression_r is NA", paste(., collapse = ", "))) }
constructs %>%
  mutate(locus = str_split(target_loci, ";")) %>% unnest(locus) %>%
  mutate(locus = str_trim(locus)) %>% filter(locus != "", locus != TF_locus_tag) %>%
  filter(!map2_lgl(strain, locus, ~ .y %in% colnames(clr_samples$conditions[[.x]]))) %>%
  distinct(strain, promoter, locus) %>%
  { if (nrow(.) > 0) { warning("target loci not in the expression matrix of their strain:"); print(.) } }

# The prior for every option (constructs carries the option of the figure)
coexpression_options = expand_grid(samples = sample_kinds, method = correlation_methods, adjustment = coexpression_adjustments,
                                   constructs %>% select(pCW, strain, TF, TF_locus_tag, target_loci, cis_trans)) %>%
  mutate(prior = pmap(list(strain, TF_locus_tag, target_loci, samples, method, adjustment), coexpression_test)) %>%
  unnest(prior) %>%
  rename(n_samples = n_conditions) %>%
  group_by(samples, method, adjustment) %>%
  mutate(coexpression_q = p.adjust(coexpression_p, method = "BH")) %>%
  ungroup() %>%
  mutate(shown = samples == display_samples & method == coexpression_method & adjustment == coexpression_adjustment)
coexpression_options %>% select(samples, method, adjustment, pCW, TF, coexpression_r) %>%
  pivot_wider(names_from = c(samples, method, adjustment), values_from = coexpression_r, names_sep = " / ") %>% print(width = 250)

constructs %>% select(pCW, strain, promoter, TF, TF_locus_tag, target_locus_tag, n_target_loci, n_target_loci_used,
                      n_conditions, TF_tu, target_tus, cis_trans, coexpression_r, coexpression_r_lo, coexpression_r_hi,
                      coexpression_q, prediction) %>%
  print(n = 20)

# effects sheet -----
# Per-construct log2(+aTc/-aTc) in LB stationary, with 3 biological replicates, one-sample t-test, BH q

lb = per_rep %>%
  filter(medium == "LB") %>%
  pivot_wider(id_cols = c(island, promoter, TF, pcw, rep), names_from = condition, values_from = GFP_OD) %>%
  mutate(log2_FC = log2(`+aTc` / `-aTc`))

effects = lb %>%
  group_by(island, promoter, TF, pcw) %>%
  summarize(effect = mean(log2_FC),
            sd = sd(log2_FC),
            n = n(),
            p = t.test(log2_FC, mu = 0)$p.value, .groups = "drop") %>%
  mutate(q_BH = p.adjust(p, method = "BH"),
         outcome = case_when(q_BH < 0.05 & effect > 0 ~ "activator",
                             q_BH < 0.05 & effect < 0 ~ "repressor",
                             .default = "no effect")) %>%
  left_join(constructs %>% select(pcw = pCW, TF_locus_tag, target_locus_tag, cis_trans, coexpression_r,
                                  coexpression_q, prediction),
            by = "pcw")   # the locus tag, because a TF name can be carried by two strains and is not an identity

message(sprintf("effects: %d constructs, %d activators, %d repressors, %d no effect",
                nrow(effects),
                sum(effects$outcome == "activator"),
                sum(effects$outcome == "repressor"),
                sum(effects$outcome == "no effect")))

# baseline sheet -----
# Per-promoter log2(medium/LB) with -aTc only (the promoter with its TF off): the replicates of the constructs carrying
# the promoter pooled (3 biological replicates per construct; 6 for a promoter tested with two TFs), one bar per promoter

no_atc = per_rep %>%
  filter(condition == "-aTc") %>%
  pivot_wider(id_cols = c(island, promoter, TF, pcw, rep), names_from = medium, values_from = GFP_OD)

baseline = map_dfr(c("LB+NaCl", "M9"), function(m){
  no_atc %>%
    filter(!is.na(.data[[m]]), !is.na(LB)) %>%
    mutate(log2_FC = log2(.data[[m]] / LB), medium = m) %>%
    group_by(island, promoter, medium) %>%
    filter(n() >= 2) %>%
    summarize(TFs = paste(sort(unique(TF)), collapse = ", "),
              mean_log2 = mean(log2_FC),
              sd = sd(log2_FC),
              n = n(),
              p = t.test(log2_FC, mu = 0)$p.value, .groups = "drop")
}) %>%
  dplyr::rename(log2_FC = mean_log2) %>%
  mutate(q_BH = p.adjust(p, method = "BH"),
         significance = case_when(q_BH < 0.001 ~ "***", q_BH < 0.01 ~ "**", q_BH < 0.05 ~ "*", .default = "ns")) %>%
  select(island, promoter, TFs, medium, log2_FC, sd, n, p, q_BH, significance)

message(sprintf("baseline: %d promoter x medium pairs; %d significant", nrow(baseline), sum(baseline$q_BH < 0.05)))

# stationary sheet -----
# Per-well values (kept for the R figure scripts to recompute replicate bars if needed)

stationary = per_well

# kinetics_ecor46 sheet -----
# Time series for the 4 ECOR-46 constructs in LB, one row per cycle pooling all the wells of the replicate plates
# The replicate plates are read a fraction of a second apart, so time_h is not a grouping key, and the well names are
# reused across plates, so the wells are counted as rows (n_distinct(well) would give 3 for 9 wells)

ecor46_k = kinetics %>%
  filter(island == "ECOR-46", medium == "LB") %>%
  group_by(island, promoter, TF, pcw, condition, cycle) %>%
  summarize(time_h = min(time_h),
            GFP_OD_mean = mean(GFP_OD),
            GFP_OD_sd = sd(GFP_OD),
            OD600_mean = mean(OD600),
            mScarlet_OD_mean = mean(mScarlet_OD),
            n_wells = n(), .groups = "drop")

ecor46_k %>% count(pcw, condition, n_wells) %>% print()   # expected: 9 wells (3 plates x 3 wells) at every cycle

message(sprintf("kinetics_ecor46: %d rows (%d pCW x %d conditions x %d cycles)",
                nrow(ecor46_k), n_distinct(ecor46_k$pcw), n_distinct(ecor46_k$condition), n_distinct(ecor46_k$cycle)))

# ecor46_locus sheet -----

bakta_e46 = bakta_genes(paste0(genome_dir, "ECOR-46/ECOR-46-bakta/ECOR-46.gff3"))
ecor46_promoters = promoter_positions %>% filter(island == "ECOR-46")

ecor46_locus = bakta_e46 %>%
  filter(contig == ecor46_contig, start < ecor46_end, end > ecor46_start) %>%
  mutate(role = coalesce(ecor46_roles[Geneid], "other"),
         label = ifelse(gene_name != "", gene_name, str_extract(Geneid, "[^_]+$"))) %>%
  rowwise() %>%
  mutate(tested_promoter = paste(ecor46_promoters$promoter[ecor46_promoters$promoter_start < end &
                                                             ecor46_promoters$promoter_end > start],
                                 collapse = ";")) %>%
  ungroup()

message(sprintf("ecor46_locus: %d CDS in the panel (%d-%d bp on %s)", nrow(ecor46_locus), ecor46_start, ecor46_end, ecor46_contig))

# ecor46_corr sheet -----
# Per-gene co-expression of AgrB and AlpA with the ECOR-46 island genes, Picard-T (coexpression_adjustment)

tf_pairs = ecor46_constructs %>% distinct(TF_locus_tag, TF)   # AlpA and AgrB
ecor46_corr_options = tibble()
for (o in transpose(expand_grid(samples = sample_kinds, method = correlation_methods, adjustment = coexpression_adjustments))){
  adj = option_matrix(o$samples, "ECOR-46", o$adjustment)
  island_genes = intersect(ecor46_locus$Geneid, colnames(adj))
  for (k in seq_len(nrow(tf_pairs))){
    tf_locus = tf_pairs$TF_locus_tag[k]
    if (!tf_locus %in% colnames(adj)){
      warning(sprintf("%s (%s) not in ECOR-46 expression table", tf_locus, tf_pairs$TF[k]))
      next
    }
    others = setdiff(island_genes, tf_locus)
    r = as.numeric(cor(adj[, tf_locus], adj[, others], method = o$method))
    ecor46_corr_options = bind_rows(ecor46_corr_options, tibble(samples = o$samples, method = o$method, adjustment = o$adjustment,
                                                                Geneid = others, TF = tf_pairs$TF[k], corr = r))
  }
}
ecor46_corr = ecor46_corr_options %>%
  filter(samples == display_samples, method == coexpression_method, adjustment == coexpression_adjustment) %>%
  select(Geneid, TF, corr)
message(sprintf("ecor46_corr: %d gene x TF correlations", nrow(ecor46_corr)))

# tf_expression sheet -----
# Native expression of each tested TF across the Picard-T conditions: DESeq2 log2 FC in the TF's strain (data-process-
# DESeq2.R of the paper), the contrasts of Figure 3g (00-utilities deseq2_orient: each medium vs LB 37°C within a growth
# phase, overnight vs exponential within a medium). padj: DESeq2 BH-adjusted p-value.

tested_tfs = constructs_meta %>% distinct(island = strain, TF, TF_locus_tag)
tf_expression = read_tsv(deseq2_table, show_col_types = FALSE) %>%
  filter(Geneid %in% tested_tfs$TF_locus_tag) %>%
  deseq2_orient() %>%
  transmute(TF_locus_tag = Geneid, comparison, medium, log2_FC = log2fc, padj) %>%
  inner_join(tested_tfs, by = "TF_locus_tag") %>%
  select(island, TF, TF_locus_tag, comparison, medium, log2_FC, padj) %>%
  arrange(island, TF, comparison, medium)
missing_tfs = setdiff(tested_tfs$TF_locus_tag, tf_expression$TF_locus_tag)
if (length(missing_tfs) > 0) warning("Tested TFs without DESeq2 values: ", paste(missing_tfs, collapse = ", "))
message(sprintf("tf_expression: %d TF x contrast values (%d with padj < 0.05)", nrow(tf_expression), sum(tf_expression$padj < 0.05, na.rm = TRUE)))

# Write the tables -----

tables = list(constructs = constructs,
              stationary = stationary,
              effects = effects,
              baseline = baseline,
              kinetics_ecor46 = ecor46_k,
              ecor46_locus = ecor46_locus,
              ecor46_corr = ecor46_corr,
              tf_expression = tf_expression,
              coexpression_options = coexpression_options,
              ecor46_corr_options = ecor46_corr_options)

dir.create(dirname(tf_reporter_file), showWarnings = FALSE, recursive = TRUE)
writexl::write_xlsx(tables, tf_reporter_file)
message(sprintf("written %d tables to %s", length(tables), tf_reporter_file))
