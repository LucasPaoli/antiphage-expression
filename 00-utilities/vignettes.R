# The marker and gene-set vignettes (05-10): the three questions of the coupling tests, their figure, the loop over
# datasets and genomes, and the example scatters (condition means +/- SD of the runs). Sourced by utilities.R.

# Tests of the vignettes -----
# For a marker (a set of genes, summarised per sample), three questions about the defense systems of a genome:
#   1. coupling: are they correlated with the marker, |r|, as much as the other genes (background_median_abs)?
#   2. specificity: is their |r| higher than the other genes' (abs_percentile; 50 = like any gene)?
#   3. direction: do they move in a consistent direction relative to the other genes (signed_percentile), and relative
#      to genes of the same GC content decile (gc_matched_percentile), i.e. beyond their AT richness?

coupling_tests = function(mat, systems, markers, background_ids, gene_decile, system_decile, summary = "profile", method = "pearson",
                          ranked = NULL){
  # mat: samples x genes (adjusted); systems: named list of gene ids; markers: gene ids; background_ids: genes compared
  # with (non-defense, non-marker, outside the element); gene_decile, system_decile: named GC deciles. summary:
  # "profile" (r with the median CLR of the markers) or "median r" (median of the r with each marker). Spearman: the
  # Pearson r of ranks; ranked = rank_columns(mat), computed once by the caller for all its marker sets (else here)
  sys_prof = profiles(mat, systems)
  if (method == "spearman"){
    if (is.null(ranked)) ranked = rank_columns(mat)
    x = ranked; sys_x = rank_columns(sys_prof); to_x = rank
  } else {
    x = mat; sys_x = sys_prof; to_x = identity
  }
  bg = x[, background_ids, drop = FALSE]
  if (summary == "profile"){
    marker_profile = to_x(row_medians(mat[, markers, drop = FALSE]))
    r_sys = cor(marker_profile, sys_x)[1, ]
    r_bg = cor(marker_profile, bg)[1, ]
  } else {
    r_sys = row_medians(cor(sys_x, x[, markers, drop = FALSE]))
    r_bg = row_medians(cor(bg, x[, markers, drop = FALSE]))
  }
  names(r_sys) = names(systems)
  dec = unname(gene_decile[names(r_bg)])
  shown = sample(seq_along(r_bg), min(n_control_display, length(r_bg)))
  list(systems = tibble(defense_system = names(systems), gc_decile = unname(system_decile[names(systems)]), corr = unname(r_sys)) %>%
         mutate(n_markers = length(markers), background_median_abs = median(abs(r_bg)),
                abs_percentile = percentile_of(abs(corr), abs(r_bg)),
                signed_percentile = percentile_of(corr, r_bg),
                gc_matched_percentile = map2_dbl(corr, gc_decile, function(r, d){
                  v = r_bg[!is.na(dec) & dec == d]
                  if (is.na(d) || length(v) < 10) NA_real_ else percentile_of(r, v)
                })),
       control = tibble(Geneid = names(r_bg)[shown], gc_decile = dec[shown], corr = unname(r_bg[shown])))
}

summarise_coupling = function(x, ...){
  # The three questions per group (e.g. dataset, adjustment): coupling (median |r| of the systems vs the genes),
  # specificity (|r| percentile, share above the 95th, binomial test), direction (signed and GC-matched percentiles,
  # Wilcoxon test against 50)
  wilcox_p = function(v) { v = v[!is.na(v)]; if (length(v) < 3) NA_real_ else wilcox.test(v, mu = 50, exact = FALSE)$p.value }
  if (nrow(x) == 0) return(tibble())
  x %>%
    group_by(...) %>%
    summarize(n_systems = n(), median_r = median(corr), share_positive = mean(corr > 0),
              median_abs_r = median(abs(corr)), genes_median_abs_r = median(background_median_abs),
              median_abs_percentile = median(abs_percentile), above_95 = mean(abs_percentile > 95),
              p_specific = binom.test(sum(abs_percentile > 95), n(), p = 0.05, alternative = "greater")$p.value,
              median_signed_percentile = median(signed_percentile), p_direction = wilcox_p(signed_percentile),
              median_gc_matched_percentile = median(gc_matched_percentile, na.rm = TRUE), p_beyond_gc = wilcox_p(gc_matched_percentile),
              .groups = "drop") %>%
    mutate(across(where(is.double), ~ signif(.x, 3)))
}

# Figures -----

source_label = function(dataset, genome){
  # Picard-T (signal), E. coli K-12 compendium (more samples), other species (generality)
  case_when(dataset == "Picard-T" ~ "Picard-T (15 E. coli strains)",
            genome == "ecoli" ~ "E. coli K-12 (PRECISE-1K)",
            TRUE ~ unname(sp_names[genome]))
}

label_sources = function(x){
  # Rows in the order of the storyline, columns in the order of the adjustments
  levels = c("Picard-T (15 E. coli strains)", "E. coli K-12 (PRECISE-1K)", sort(setdiff(unname(sp_names), "Escherichia coli")))
  x %>% mutate(source = factor(source_label(dataset, genome), levels = rev(levels)),
               adjustment = factor(adjustment, levels = adjustment_levels))
}

plot_coupling = function(systems, control, xlab, facet_rows = NULL, rows = NULL, adjustments = adjustment_levels, highlight = NULL){
  # As Figure 3i, one panel per adjustment: in each row, the background genes (grey), overlaid with the distribution of
  # the defense systems (outline, rows with at least 5 systems) and the systems as points (what AT richness explains:
  # the AT adjusted column). rows: a
  # column to use as rows instead of the data source (e.g. one row per iModulon); adjustments: the columns shown;
  # highlight: a logical column of systems drawn in black (e.g. systems carried by the element)
  if (!is.null(rows)){
    systems = systems %>% mutate(source = .data[[rows]]); control = control %>% mutate(source = .data[[rows]])
    label_sources = function(x) x %>% mutate(source = factor(source, levels = rev(sort(unique(c(systems$source, control$source))))),
                                             adjustment = factor(adjustment, levels = adjustment_levels))
  }
  systems = systems %>% filter(adjustment %in% adjustments); control = control %>% filter(adjustment %in% adjustments)
  outline = label_sources(systems) %>% group_by(across(any_of(c("source", "adjustment", facet_rows)))) %>% filter(n() >= 5) %>% ungroup()
  label_sources(systems) %>%
    ggplot(aes(x = corr, y = source)) +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.2) +
    geom_violin(color = "grey80", fill = "grey80", alpha = .2, scale = "width", data = label_sources(control)) +
    geom_violin(fill = NA, scale = "width", data = outline) +
    geom_jitter(height = 0.2, width = 0, size = 0.3, color = "grey30", data = if (is.null(highlight)) label_sources(systems) else label_sources(systems) %>% filter(!.data[[highlight]] %in% TRUE)) +
    { if (!is.null(highlight)) geom_jitter(height = 0.2, width = 0, size = 0.6, color = "black", data = label_sources(systems) %>% filter(.data[[highlight]] %in% TRUE)) } +
    facet_grid(rows = if (is.null(facet_rows)) NULL else vars(.data[[facet_rows]]), cols = vars(adjustment), drop = TRUE, scales = "free_y", space = "free_y") +
    scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
    xlab(xlab) +
    theme_minimal() +
    theme(axis.title.y = element_blank(), text = element_text(size = 6), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
}

# Vignette loop -----

load_vignette_inputs = function(){
  # Expression of both datasets as a getter of matrices, matrix(key), for each key (dataset, genome, samples, centring):
  # Picard-T conditions and runs (sample_kinds, centring "none"), iModulons samples and conditions in each centring
  # (imodulons_matrices); the genes of each genome (genes), growth phase of the Picard-T samples, defense genes of both
  # datasets, GC content and names of all genes
  picardt = map_dfr(set_names(sample_kinds), picardt_expression, .id = "samples")
  im = imodulons_matrices()
  keys = bind_rows(picardt %>% distinct(genome = reference, samples) %>% mutate(dataset = "Picard-T", centring = "none"),
                   expand_grid(genome = im$references, im$options) %>% mutate(dataset = "iModulons")) %>%
    select(dataset, genome, samples, centring) %>% arrange(dataset, genome, samples, centring)
  matrix = function(key){
    if (key$dataset == "iModulons") return(im$get(key$genome, key$samples, key$centring))
    clr_matrix(picardt[picardt$reference == key$genome & picardt$samples == key$samples, ] %>% select(sample, Geneid, clr))
  }
  list(keys = keys, matrix = matrix,
       genes = bind_rows(picardt %>% distinct(dataset = "Picard-T", genome = reference, Geneid),
                         im$genes %>% transmute(dataset = "iModulons", genome = reference, Geneid)),
       phase_of = picardt %>% distinct(sample, phase) %>% deframe(),   # run and condition names are distinct
       condition_of = picardt %>% filter(samples == "runs") %>% distinct(sample, condition) %>% deframe(),   # condition of each run
       defenses = bind_rows(
         read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
           transmute(dataset = "Picard-T", genome = reference, defense_system, defense_type, Geneid),
         read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
           transmute(dataset = "iModulons", genome = reference, defense_system, defense_type, Geneid = imodulons_gene_Id)) %>%
         distinct(),
       gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% select(dataset, genome, Geneid, gene_name, gc))
}

marker_vignette = function(inputs, markers, min_markers = 1, summary = "profile", exclude = NULL){
  # Genome by genome: defense systems (median CLR of their genes) vs the markers of the genome (dataset, genome, Geneid,
  # gene_name, and optionally marker: one test per marker set), with the three questions of coupling_tests, for each
  # adjustment (adjustment_levels: raw and AT adjusted), each of
  # correlation_methods and each key of inputs (samples, centring; columns samples, centring, method; figures:
  # shown_option). Background:
  # non-defense genes outside the marker set, and outside exclude (dataset, genome, marker, Geneid: e.g. all the genes of
  # a mobile element whose marker genes are tested).
  if (!"marker" %in% names(markers)) markers = markers %>% mutate(marker = "markers")
  results = list(); markers_used = list()
  done = character()
  for (key in inputs$keys %>% semi_join(markers, by = c("dataset", "genome")) %>% transpose()){
    mat = inputs$matrix(key)
    genome_defenses = inputs$defenses %>% filter(dataset == key$dataset, genome == key$genome, Geneid %in% colnames(mat))
    genome_markers = markers %>% filter(dataset == key$dataset, genome == key$genome, Geneid %in% colnames(mat), !Geneid %in% genome_defenses$Geneid) %>%
      group_by(marker) %>% filter(n() >= min_markers) %>% ungroup()
    if (nrow(genome_defenses) == 0 || nrow(genome_markers) == 0) next
    genome_gc = inputs$gene_gc %>% filter(dataset == key$dataset, genome == key$genome, Geneid %in% colnames(mat), !is.na(gc))
    bg_gc = genome_gc %>% filter(!Geneid %in% genome_defenses$Geneid)
    gene_decile = setNames(gc_decile(bg_gc$gc, bg_gc$gc), bg_gc$Geneid)
    systems = split(genome_defenses$Geneid, genome_defenses$defense_system)
    system_decile = map_dbl(systems, ~ gc_decile(median(genome_gc$gc[genome_gc$Geneid %in% .x]), bg_gc$gc))
    at_profile = profiles(mat, list(names(gene_decile)[gene_decile == at_profile_decile]))[, 1]
    for (adjustment in adjustment_levels){
      adjusted = adjust_matrix(mat, adjustment, at_profile)
      for (method in vignette_methods){
       ranked = if (method == "spearman") rank_columns(adjusted) else NULL   # once for all marker sets
       for (m in unique(genome_markers$marker)){
        ids = genome_markers$Geneid[genome_markers$marker == m]
        excluded = if (is.null(exclude)) character() else exclude$Geneid[exclude$dataset == key$dataset & exclude$genome == key$genome & exclude$marker == m]
        res = coupling_tests(adjusted, systems, ids, setdiff(colnames(mat), c(ids, excluded, genome_defenses$Geneid)), gene_decile, system_decile, summary, method, ranked)
        results[[length(results) + 1]] = map(res, ~ .x %>% mutate(dataset = key$dataset, genome = key$genome, samples = key$samples, centring = key$centring,
                                                                  method = method, marker = m, adjustment = adjustment, .before = 1))
       }
      }
    }
    if (!paste(key$dataset, key$genome) %in% done) markers_used[[length(markers_used) + 1]] = genome_markers   # once per genome
    done = c(done, paste(key$dataset, key$genome))
    message(sprintf("  %s %s (%s, %s): %d samples, %d defense systems, %d marker sets (%d genes)", key$dataset, key$genome, key$samples, key$centring, nrow(mat), length(systems),
                    n_distinct(genome_markers$marker), nrow(genome_markers)))
  }
  list(systems = map_dfr(results, "systems") %>%
         left_join(inputs$defenses %>% distinct(dataset, genome, defense_system, defense_type), by = c("dataset", "genome", "defense_system")),
       control = map_dfr(results, "control") %>% shown_option(),   # display only: the option the figures show (tests use all genes)
       markers = bind_rows(markers_used))
}

# Examples: condition means +/- SD on both axes -----

picardt_condition_key = function(condition) str_remove(condition, "^B[^-]+-")   # medium and phase (M1-Expo), without the
                                                                              # strain code (B{strain}-M-phase): across strains
phase_colors = c("Expo" = "#7FA6C1", "ON" = "#1F3B57")   # growth phases of the example scatters

example_profile = function(cond_mat, run_mat, run_condition, genes, key = identity){
  # Median CLR of `genes` in each condition (cond_mat: conditions x genes, replicate runs averaged) with its SD over the
  # replicate runs of the condition (run_mat: runs x genes; run_condition: the condition of each run, named by run), for
  # the example scatters. key: a function of the condition name, to pool conditions across strains (e.g.
  # picardt_condition_key: one point per medium and phase across strains)
  g = intersect(genes, intersect(colnames(cond_mat), colnames(run_mat)))
  if (length(g) == 0) return(tibble(condition = character(), value = numeric(), sd = numeric(), n_runs = integer()))
  runs = tibble(run = rownames(run_mat), value = profiles(run_mat, list(g))[, 1]) %>%
    mutate(condition = unname(run_condition[run])) %>% filter(!is.na(condition))
  weights = runs %>% count(condition, name = "n")
  tibble(condition = rownames(cond_mat), value = profiles(cond_mat, list(g))[, 1]) %>%
    inner_join(weights, by = "condition") %>%
    group_by(condition = key(condition)) %>% summarize(value = weighted.mean(value, n), .groups = "drop") %>%
    left_join(runs %>% group_by(condition = key(condition)) %>% summarize(sd = sd(value), n_runs = n(), .groups = "drop"), by = "condition")
}

plot_example = function(ex, xlab, ylab, subtitle = NULL, method = vignette_method){
  # One point per condition (ex: condition, phase, x, x_sd, y, y_sd): mean +/- SD of the replicate runs on both axes (as
  # Figure 4g), coloured by growth phase; the subtitle gives the r of the points (raw CLR) and of their AT-adjusted values
  ex %>%
    ggplot(aes(x = x, y = y)) +
    geom_segment(aes(x = x - x_sd, xend = x + x_sd, yend = y), linewidth = 0.25, colour = "grey60", na.rm = TRUE) +
    geom_segment(aes(y = y - y_sd, yend = y + y_sd, xend = x), linewidth = 0.25, colour = "grey60", na.rm = TRUE) +
    geom_point(aes(colour = phase), size = 1) +
    scale_colour_manual(values = phase_colors, name = NULL) +
    labs(x = xlab, y = ylab, subtitle = subtitle) +
    theme_minimal() +
    theme(text = element_text(size = 6), plot.subtitle = element_text(size = 6), panel.grid.minor = element_blank(),
          legend.position = "bottom", legend.key.size = unit(2, "mm"))
}

adjustment_short = c("raw" = "raw", "AT adjusted" = "AT")

plot_vignette_example = function(ex, xlab, detail = NULL){
  # plot_example of a vignette_example table (read back from the result file): the system against the marker profile;
  # subtitle: strain and system (and detail, e.g. the element), r of the points (raw) and of their AT-adjusted values
  ex = ex %>% mutate(across(c(x, x_sd, y, y_sd), as_number))
  system = str_remove(str_remove(ex$defense_system[1], "^.*contig_[0-9]+_"), "_[0-9]+$")
  symbol = c("pearson" = "r", "spearman" = "rho")[[vignette_method]]
  plot_example(ex, xlab, paste0(system, " (median CLR)"),
               subtitle = paste0(str_wrap(paste0(ex$genome[1], " ", system, if (!is.null(detail)) paste0(" vs ", detail) else ""), 32), "\n",
                                 str_wrap(sprintf("%s: %s (n = %d)", symbol, ex$corr_label[1], nrow(ex)), 32)))
}

vignette_example = function(inputs, systems, markers, example = NULL){
  # The example of a marker vignette: one Picard-T defense system against one marker set, condition by condition (raw
  # CLR, condition means +/- SD of the runs). systems: the systems table of marker_vignette (filtered as needed, e.g.
  # systems outside the element); markers: dataset, genome, Geneid (and marker); example: c(genome, defense_system,
  # marker; NA: its marker with the highest |r|) or NULL, i.e. the system with the highest |r| (raw, display_samples,
  # vignette_method); an example not found falls back to the latter, with a message
  if (!"marker" %in% names(markers)) markers = markers %>% mutate(marker = "markers")
  candidates = systems %>% filter(dataset == "Picard-T", samples == display_samples, method == vignette_method, adjustment == "raw")
  pick = if (is.null(example)) candidates[0, ] else candidates %>%   # marker NA: the marker with the highest |r| for that system
    filter(genome == example[["genome"]], defense_system == example[["defense_system"]], is.na(example[["marker"]]) | marker == example[["marker"]]) %>%
    slice_max(abs(corr), n = 1, with_ties = FALSE)
  if (!is.null(example) && nrow(pick) == 0) message("  example not found (", paste(example, collapse = ", "), "): the system with the highest |r|")
  if (nrow(pick) == 0) pick = candidates %>% slice_max(abs(corr), n = 1, with_ties = FALSE)
  key = list(dataset = "Picard-T", genome = pick$genome, centring = "none")
  cond_mat = inputs$matrix(c(key, samples = "conditions")); run_mat = inputs$matrix(c(key, samples = "runs"))
  system_genes = inputs$defenses$Geneid[inputs$defenses$dataset == "Picard-T" & inputs$defenses$genome == pick$genome & inputs$defenses$defense_system == pick$defense_system]
  marker_genes = markers$Geneid[markers$dataset == "Picard-T" & markers$genome == pick$genome & markers$marker == pick$marker]
  x = example_profile(cond_mat, run_mat, inputs$condition_of, marker_genes)
  y = example_profile(cond_mat, run_mat, inputs$condition_of, system_genes)
  # r of the plotted profiles (system against the median of the markers), raw and AT adjusted: the numbers of the panel
  # (the violins show the vignette's statistic, the median of the system's r with each marker gene, which differs)
  genome_defense = inputs$defenses$Geneid[inputs$defenses$dataset == "Picard-T" & inputs$defenses$genome == pick$genome]
  at = profiles(cond_mat, list(at_rich_genes(inputs$gene_gc %>% filter(dataset == "Picard-T", genome == pick$genome), colnames(cond_mat), genome_defense)))[, 1]
  corr_options = map_dfr(adjustment_levels, function(a){
    m = adjust_matrix(cond_mat, a, at)
    tibble(adjustment = a, corr = cor(profiles(m, list(intersect(marker_genes, colnames(m))))[, 1], profiles(m, list(intersect(system_genes, colnames(m))))[, 1],
                                      method = vignette_method))
  })
  inner_join(x %>% select(condition, x = value, x_sd = sd), y %>% select(condition, y = value, y_sd = sd), by = "condition") %>%
    mutate(phase = unname(inputs$phase_of[condition]), genome = pick$genome, defense_system = pick$defense_system, marker = pick$marker,
           n_marker_genes = length(intersect(marker_genes, colnames(cond_mat))),
           corr_label = paste(sprintf("%s %.2f", adjustment_short[corr_options$adjustment], corr_options$corr), collapse = ", "))
}
