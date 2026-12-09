# Expression matrices of both datasets: Picard-T CLR (conditions, runs), the AT adjustment, GC
# content deciles, the DESeq2 contrasts of the paper and the DE calls (genes, defense systems), the CLR recipe of counts
# (VST, per kb, CLR), and the iModulons matrices (samples / conditions, centrings).
# Sourced by utilities.R (paths and settings there).

# Co-expression matrices and adjustments -----

deseq2_orient = function(x){
  # Keeps the DESeq2 contrasts of Figure 3g and orients them: each medium vs LB 37°C within a growth phase (treatment / LB 37°C),
  # and overnight vs exponential within a medium (ON / Expo). DESeq2 log2 FC are log2(condition_1 / condition_2).
  x %>%
    mutate(medium_1 = str_remove(condition_1, "_at_.*"), growth_1 = str_remove(condition_1, ".*_at_"),
           medium_2 = str_remove(condition_2, "_at_.*"), growth_2 = str_remove(condition_2, ".*_at_")) %>%
    filter((growth_1 == growth_2 & medium_1 != medium_2 & (medium_1 == deseq2_reference_medium | medium_2 == deseq2_reference_medium)) |
             (medium_1 == medium_2 & growth_1 != growth_2)) %>%
    mutate(comparison = case_when(medium_1 == medium_2 ~ "Overnight vs exponential",
                                  growth_1 == "Expo" ~ "Exponential", TRUE ~ "Overnight"),
           medium = ifelse(medium_1 == deseq2_reference_medium & medium_1 != medium_2, medium_2, medium_1),
           log2fc = case_when(comparison == "Overnight vs exponential" ~ ifelse(growth_1 == "Expo", -log2FoldChange, log2FoldChange),
                              TRUE ~ ifelse(medium_1 == deseq2_reference_medium, -log2FoldChange, log2FoldChange)))
}

fisher_p = function(p){
  # Fisher's combination of p-values, by the function the paper used (poolr::fisher, adjust = "none" by default: no
  # correction for dependence between the genes of a system). Missing p-values are dropped, and a system with none has
  # no combined p-value, which poolr does not handle itself
  p = p[!is.na(p)]
  if (length(p) == 0) NA_real_ else poolr::fisher(p)$p
}

partial_corr_test = function(x, y, method = "pearson", n_covariates = 0){
  # Correlation of two profiles with its p-value and a one standard error interval, shared by the TF co-expression
  # table (07-local-regulation/0-prep-TF-data.R) and the CRISPR marker follow-up (08-figures/figure-5).
  # The profiles are already adjusted (adjust_matrix above), so every covariate removed from both costs one degree of
  # freedom: the result is a partial correlation. Spearman is the Pearson r of the ranks, and its standard error
  # carries the 1.06 variance factor of Fieller et al. 1957. The interval is r +/- 1 se through Fisher's z (~68%), the
  # scale of the +/- sd of the reporter effects.
  # Not lm(y ~ x + covariate), although that would count the degrees of freedom by itself: it ranks before removing the
  # covariate where this ranks after, which is a different test, and the Spearman option is the one the figures show.
  ok = is.finite(x) & is.finite(y)
  x = x[ok]; y = y[ok]; n = length(x)
  df = n - 2 - n_covariates
  if (df < 2) return(tibble(corr = NA_real_, corr_lo = NA_real_, corr_hi = NA_real_, p = NA_real_, n_samples = n))
  r = cor(x, y, method = method)
  se = sqrt(ifelse(method == "spearman", 1.06, 1) / (df - 1))
  tibble(corr = r, corr_lo = tanh(atanh(r) - se), corr_hi = tanh(atanh(r) + se),
         p = 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df), n_samples = n)
}

de_status = function(log2fc, padj){
  # up / down / not DE (padj NA: not DE, as in the paper); thresholds de_padj_threshold, de_log2fc_threshold (utilities.R)
  case_when(!is.na(padj) & padj <= de_padj_threshold & !is.na(log2fc) & log2fc >= de_log2fc_threshold ~ "up",
            !is.na(padj) & padj <= de_padj_threshold & !is.na(log2fc) & log2fc <= -de_log2fc_threshold ~ "down",
            TRUE ~ "not DE")
}

de_systems = function(genes, defense, ...){
  # DE call of each defense system (Figure 3g, SOS experiment): the median log2 FC of its genes and the Fisher combination
  # of their adjusted p-values (as the paper); genes: reference, Geneid, log2fc, padj and the grouping columns (...)
  genes %>%
    inner_join(defense %>% distinct(reference, defense_system, Geneid), by = c("reference", "Geneid")) %>%
    group_by(reference, defense_system, ...) %>%
    summarize(n_genes = n(), log2fc = median(log2fc, na.rm = TRUE), padj = fisher_p(padj), .groups = "drop") %>%
    mutate(status = de_status(log2fc, padj))
}

vst_clr = function(counts, length_bp){
  # CLR of one strain's RNA-seq counts (genes x runs matrix of integers; length_bp: gene lengths): DESeq2 variance
  # stabilising transformation of all the runs (blind), back to the count scale (2^VST), per kb, then log2 centred
  # log-ratio per run (log2(x / geometric mean of x) = log2 x - mean(log2 x))
  # Not quite the recipe of the Picard-T table: that one is DESeq2::vst(nsub = 4000), the parametric fit on a subset of
  # the genes (01-data-preprocessing/from-counts/01-process-transcripto.R), where this fits the dispersions on every gene. The two are
  # close but not identical; this is the one the SOS experiment uses, which has its own counts and far fewer genes.
  log2_per_kb = DESeq2::varianceStabilizingTransformation(counts) - log2(length_bp / 1000)
  sweep(log2_per_kb, 2, colMeans(log2_per_kb))
}

picardt_expression = function(samples = display_samples){
  # Picard-T CLR, one row per strain, sample and gene (reference, sample, condition, phase, Geneid, clr): samples =
  # "conditions" (replicate runs averaged, sample = condition) or "runs" (every QC-passed run, sample = run_accession);
  # both from 01-picardt-correlations.R
  assertthat::assert_that(samples %in% sample_kinds)
  if (samples == "conditions") return(read_tsv(condition_clr_table, show_col_types = FALSE) %>%
                                        transmute(reference, sample = condition, condition, phase, Geneid, clr))
  read_tsv(run_clr_table, show_col_types = FALSE) %>% transmute(reference, sample = run_accession, condition, phase, Geneid, clr)
}

conditions_without_run = function(run_expression, run = cbass_excluded_run){
  # Conditions built from runs with one run left out: the mean of that run's condition is taken over its other runs,
  # every other condition unchanged. Figure 2H and version b of Suppl. Figure 3B are both drawn on this, so that the
  # main panel shows the locus without the run the supplement singles out.
  assertthat::assert_that(run %in% run_expression$sample,
                          msg = paste("Well,", run, "is not among the runs of this table"))
  left = run_expression %>% filter(sample != run)
  dropped = setdiff(unique(run_expression$condition), unique(left$condition))
  assertthat::assert_that(length(dropped) == 0,
                          msg = paste("Well, leaving out", run, "empties its condition:", paste(dropped, collapse = ", ")))
  left %>%
    group_by(reference, condition, phase, Geneid) %>%
    summarize(clr = mean(clr), .groups = "drop") %>%
    transmute(reference, sample = condition, condition, phase, Geneid, clr)
}

condition_rank = function(expression = NULL){
  # The rank of every gene among the genes of its strain, in each condition, as a percentage where 0 is the most
  # expressed gene of that strain in that condition. One row per strain, condition and gene, so about twelve values
  # a gene, which is the spread Figure 5A draws and which Figure 2A takes the median of.
  # The gene's value in a condition is the median of its runs, taken before the rank so that one run with an odd
  # library cannot move a gene on its own. The CLR is a monotone transform of the counts per kb within a run, so
  # ranking it ranks the expression, as ranking the counts per kb does.
  if (is.null(expression)) expression = picardt_expression("runs")
  expression %>%
    group_by(reference, condition, Geneid) %>%
    summarize(clr = median(clr), .groups = "drop") %>%
    group_by(reference, condition) %>%
    mutate(top_percent = 100 * (1 - rank(clr, ties.method = "first") / n())) %>%
    ungroup()
}

clr_matrix = function(expression, sample_col = "sample", drop_constant = TRUE){
  # samples x genes CLR matrix (rows sorted by sample), genes with a missing value (and by default no variance) removed
  wide = expression %>% pivot_wider(id_cols = all_of(sample_col), names_from = Geneid, values_from = clr) %>% arrange(.data[[sample_col]])
  mat = as.matrix(wide %>% select(-all_of(sample_col)))
  rownames(mat) = wide[[sample_col]]
  keep = !apply(is.na(mat), 2, any)
  if (drop_constant) keep = keep & apply(mat, 2, sd) > 0
  mat[, keep, drop = FALSE]
}

residualise = function(mat, covariate){
  # Columns of mat without their linear dependence on a covariate: partial correlations once correlated
  a = covariate - mean(covariate)
  mat = sweep(mat, 2, colMeans(mat))
  mat - outer(a, colSums(a * mat)) / sum(a^2)
}

at_rich_genes = function(gene_gc, genes, defense_ids){
  # the AT-rich genes of the AT adjustment: non-defense genes of GC decile at_profile_decile among genes (gene_gc: Geneid,
  # gc of one genome); their median profile is the AT-rich profile
  bg = gene_gc %>% filter(Geneid %in% genes, !Geneid %in% defense_ids, !is.na(gc))
  bg$Geneid[gc_decile(bg$gc, bg$gc) == at_profile_decile]
}

adjusted_expression = function(expression, adjustment, gene_gc, defense_ids){
  # one strain's expression (sample, phase, Geneid, clr), adjusted (adjustment_levels) and back in long format, for the
  # panels that draw their correlations from the expression (locus heatmaps)
  mat = clr_matrix(expression %>% select(sample, Geneid, clr))
  at = profiles(mat, list(at_rich_genes(gene_gc, colnames(mat), defense_ids)))[, 1]
  as_tibble(adjust_matrix(mat, adjustment, at), rownames = "sample") %>%
    pivot_longer(-sample, names_to = "Geneid", values_to = "clr")
}

adjust_matrix = function(mat, adjustment, at_profile = NULL){
  # One of adjustment_levels: raw, or AT adjusted (the linear dependence on the AT-rich profile removed, i.e. partial
  # correlation given the AT-rich genes)
  if (adjustment == "AT adjusted") mat = residualise(mat, at_profile)
  mat
}

# GC content deciles -----

gc_decile = function(x, reference){
  # Decile of GC content x among the reference genes (the non-defense genes of the genome): 1 = AT-rich
  pmin(n_gc_bins, pmax(1, ceiling(ecdf(reference)(x) * n_gc_bins)))
}

# iModulons matrices -----


imodulons_sample_table = function(reference){
  # project and condition of each sample (iModulonDB {dataset}/sample_table.csv; first column: sample id); none if absent
  file = paste0(data_dir, imodulons_dataset_dict[reference], "/sample_table.csv")
  if (is.na(imodulons_dataset_dict[reference]) || !file.exists(file)) return(tibble(run_accession = character(), condition_id = character(), project = character()))
  meta = read_csv(file, col_types = cols(.default = "c"), name_repair = "unique_quiet", show_col_types = FALSE)
  tibble(run_accession = meta[[1]], condition_id = ifelse(is.na(meta$condition), NA_character_, paste(meta$project, meta$condition, sep = "__")),
         project = meta$project)
}

imodulons_matrices = function(uncentred = NULL){
  # A getter of samples x genes matrices of the compendia for each option, get(reference, samples, centring): uncentred
  # CLR (imodulons_transcripto_table), project centred (the same, minus each gene's mean in its project; samples without
  # a project together), reference centred (imodulons_x_table, compendia of the uncentred table only; if the table is
  # missing, this option is left out: options); samples or condition means (project and condition; samples without a
  # condition are their own). Genes with a missing value or no variance are left out (clr_matrix).
  # uncentred: the uncentred table if already read (reference, Geneid, run_accession, clr)
  if (is.null(uncentred)) uncentred = read_tsv(imodulons_transcripto_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE)
  uncentred = uncentred %>% select(reference, Geneid, run_accession, clr)
  references = sort(unique(uncentred$reference))
  x = if (file.exists(imodulons_x_table)) read_tsv(imodulons_x_table, col_select = c(reference, Geneim, run_accession, expr), show_col_types = FALSE) %>%
    filter(reference %in% references) %>% transmute(reference, Geneid = as.character(Geneim), run_accession, clr = expr) else NULL
  if (is.null(x)) message("  no ", imodulons_x_table, ": reference-centred iModulons option left out")
  meta = map_dfr(set_names(references), imodulons_sample_table, .id = "reference")
  get = function(reference, samples, centring){
    long = if (centring == "reference centred") x else uncentred
    mat = clr_matrix(long[long$reference == reference, ] %>% select(sample = run_accession, Geneid, clr))
    m = meta[meta$reference == reference, ]
    if (centring == "project centred"){
      project = coalesce(m$project[match(rownames(mat), m$run_accession)], "unassigned")
      mat = mat - rowsum(mat, project)[project, , drop = FALSE] / as.vector(table(project)[project])
      mat = mat[, apply(mat, 2, sd) > 0, drop = FALSE]
    }
    if (samples == "conditions"){
      condition = coalesce(m$condition_id[match(rownames(mat), m$run_accession)], rownames(mat))
      sums = rowsum(mat, condition)   # one row per condition (sorted)
      mat = sums / as.vector(table(condition)[rownames(sums)])
      mat = mat[, apply(mat, 2, sd) > 0, drop = FALSE]
    }
    mat
  }
  list(get = get, references = references, meta = meta,
       options = expand_grid(samples = imodulons_sample_kinds, centring = centring_kinds) %>% filter(!is.null(x) | centring != "reference centred"),
       genes = uncentred %>% distinct(reference, Geneid))
}
