# Figure 2 helpers: defense categories, expression level and dynamic range rows, locus correlation heatmaps. Sourced
# by utilities.R.

theme_figure = function(minor_grid_y = FALSE){
  # The look the panels of the revision share: 6 pt text, no legend, no y axis title, and no horizontal major grid,
  # since the y axis is categorical in most of them. It was written out identically in four scripts.
  # minor_grid_y = TRUE keeps the horizontal minor grid, which Figures 1C, 1D, 1G and 1H are read off; everywhere else
  # the whole minor grid is off. Panels add their own theme() after this one, as they did before.
  theme_minimal() +
    theme(legend.position = "none",
          axis.title.y = element_blank(),
          panel.grid.major.y = element_blank(),
          text = element_text(size = 6)) +
    (if (minor_grid_y) theme(panel.grid.minor.x = element_blank()) else theme(panel.grid.minor = element_blank()))
}

system_label = function(x) str_remove(str_remove(x, "^.*(ordered|contig_[0-9]+)_"), "_[0-9]+$")   # a defense system's id without its contig and index

# The arrows of a gene track, with each gene's name inside its own. The locus comes from orient_locus()
# (00-utilities/utilities.R), so the arrows follow drawn_strand and a mirrored locus reads in the direction it is
# transcribed; the names come from a column `gene`. Layers rather than a plot, because Figure 3A puts a coordinate
# axis under its track and the tracks of Figures 4C and 5B do not.
gene_track_layers = function(locus, fill = "grey50"){
  polygons = locus %>%
    select(Geneid, start = drawn_start, end = drawn_end, strand = drawn_strand) %>%
    mutate(poly = pmap(list(start, end, strand), gene_arrow, head_bp = 0.02 * (max(end) - min(start)))) %>%   # 00-utilities
    unnest(poly)
  list(geom_polygon(aes(x = x, y = y, group = Geneid), data = polygons, fill = fill, colour = "grey30", linewidth = 0.2),
       geom_text(aes(x = x, y = 0, label = gene), data = locus, colour = "white", size = 4 / .pt),
       scale_y_continuous(limits = c(-0.6, 0.6)))
}

# The gene of a defense annotation, without the system types and the copy index DefenseFinder appends:
# cas6e_I_II_III_IV_V_VI_1 is cas6e, cse2gr11_I-E_2 is cse2gr11. The index is counted per strain, so one gene carries
# a different one in two strains (cse2gr11_I-E_1 in BW25113, cse2gr11_I-E_2 in ECOR-46). Stripping it is what lets the
# two loci of Figure 5 be placed on each other: joined on the full annotation, those two were never the same gene, so
# ECOR-46's cse2 was dropped from Figure 5B and the two strains sat in different columns of Suppl. Figure 14.
gene_label = function(defense_annotation) str_remove(defense_annotation, "(_(I{1,3}|IV|VI?|I-[A-F]))+_[0-9]+$")

significance_stars = function(p, none = "n.s."){
  # *** / ** / * at 0.001, 0.01 and 0.05; none: how a p above 0.05 is labelled, which differs by panel ("" where the
  # bar is left bare rather than marked not significant)
  case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ none)
}

# Figure 2: expression level and dynamic range -----

defense_category_colors = c("CRISPR-Cas" = "#6B7B3C", "RM" = "#FBB7A0", "Other" = "#0F3C5F")   # as Figure 2f-g of the paper
defense_category = function(defense_type){
  factor(case_when(is_crispr_cas(defense_type) ~ "CRISPR-Cas", defense_type == "RM" ~ "RM", .default = "Other"),   # 00-utilities
         levels = rev(c("RM", "CRISPR-Cas", "Other")))
}

short_subtype = function(x){
  # Short defense subtype for labels: CAS_Class1-Subtype-I-E -> CAS I-E, RM_Type_IV -> RM type IV
  x %>% str_replace("_Class[0-9]-Subtype-", " ") %>% str_replace("_Type_", " type ") %>% str_replace_all("_", " ")
}

dynamic_range_rows = function(genes){
  # Dynamic range (max - min CLR of a gene across conditions, log2) of defense genes against the other genes of their
  # genome (strain or species), one row per genome. genes: stratum, defense (logical), category (defense genes), log2fc.
  #   background : per genome, median and interquartile range of the other genes
  #   defense    : defense genes, with whether they lie above the median of their genome
  #   test       : share of defense genes above the median of their genome (50% expected by construction for a gene
  #                like the others), exact binomial test against 50%, overall and per genome
  genes = genes %>% filter(!is.na(log2fc))
  background = genes %>%
    filter(!defense) %>%
    group_by(stratum) %>%
    summarize(n_genes = n(), median = median(log2fc), q1 = quantile(log2fc, 0.25), q3 = quantile(log2fc, 0.75), .groups = "drop")
  defense = genes %>%
    filter(defense) %>%
    inner_join(background %>% select(stratum, background_median = median), by = "stratum") %>%
    mutate(above = log2fc > background_median)
  per_stratum = defense %>%
    group_by(stratum) %>%
    summarize(n_defense_genes = n(), share_above = mean(above), median_difference = median(log2fc - background_median), .groups = "drop")
  overall = binom.test(sum(defense$above), nrow(defense), p = 0.5)
  test = tibble(n_strata = n_distinct(defense$stratum), n_defense_genes = nrow(defense), share_above = mean(defense$above),
                median_difference = median(defense$log2fc - defense$background_median), p_binomial = overall$p.value) %>%
    mutate(stars = significance_stars(p_binomial))
  list(background = background, defense = defense, per_stratum = per_stratum, test = test)
}

plot_dynamic_range_rows = function(ranges, row_labels = NULL, x_max = NA){
  # One row per genome on the absolute dynamic range axis: the other genes as a box (interquartile range and median, no
  # whiskers), defense genes as points coloured by category; dashed lines at 2- and 4-fold (1 and 2 log2) to read the
  # magnitude; the subtitle gives the share of defense genes above their genome's median (50% expected).
  # row_labels: named vector stratum -> label, in the display order (top to bottom); default: by background median
  if (is.null(row_labels)) row_labels = ranges$background %>% arrange(median) %>% pull(stratum) %>% set_names(., .)
  row_labels = row_labels[names(row_labels) %in% ranges$background$stratum]
  to_row = function(x) x %>% mutate(row = factor(row_labels[stratum], levels = rev(unname(row_labels))))
  label = with(ranges$test, sprintf("Defense genes above their genome's median:\n%d%% (50%% expected) %s", round(100 * share_above), stars))
  fold_lines = tibble(x = c(1, 2), label = c("2-fold", "4-fold"), hjust = c(1.1, -0.1))   # labels on either side of their line
  ggplot() +
    geom_vline(aes(xintercept = x), linetype = "dashed", linewidth = 0.2, colour = "grey40", data = fold_lines) +
    geom_text(aes(x = x, y = Inf, label = label, hjust = hjust), vjust = -0.3, size = 1.6, colour = "grey40", data = fold_lines) +
    geom_point(aes(x = log2fc, y = row, colour = category), size = 0.5, alpha = 0.6, position = position_jitter(height = 0.2, width = 0, seed = 1),
               data = to_row(ranges$defense)) +
    geom_crossbar(aes(x = median, xmin = q1, xmax = q3, y = row), width = 0.6, linewidth = 0.3, fatten = 1.5, colour = "grey20", fill = NA,
                  data = to_row(ranges$background)) +   # drawn over the points: the reference of each row
    scale_colour_manual(values = defense_category_colors) +
    scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(clip = "off") +
    labs(x = "Max. log2 fold change across conditions", subtitle = label) +
    theme_minimal() +
    theme(axis.title.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), text = element_text(size = 6),
          plot.subtitle = element_text(size = 5.5, margin = margin(b = 6)), legend.title = element_blank(), legend.key.size = unit(2, "mm"))
}

locus_label = function(defense_annotation, gene_name, product){
  # Short gene label for locus panels: the defense annotation without its system prefix (CBASS__Jab -> Jab), else the
  # gene name, else the first word of the product
  case_when(!is.na(defense_annotation) ~ str_remove(defense_annotation, "^.*__"),
            !is.na(gene_name) ~ gene_name,
            TRUE ~ str_trunc(word(replace_na(product, "?"), 1), 10))
}

plot_locus_correlations = function(locus, expression, title = NULL, digits = 1, method = "pearson", values = nrow(locus) <= 8){
  # Correlation matrix of the genes of a locus (upper triangle, r and its value) with the genes on the diagonal, shaded
  # by TU, so that a block breaking at a TU boundary (regulation between TUs) or inside a TU (uncoupling within a TU)
  # reads directly. locus: Geneid, label, tu_id, Start (one row per gene); expression: Geneid, sample, clr; method:
  # "pearson" (as Figure 2f) or "spearman" (robust to a single extreme condition, for one locus over ~12 conditions);
  # values: print r in the tiles (default up to 8 genes, colour only beyond)
  locus = locus %>% arrange(Start) %>% mutate(k = row_number(), tu = as.integer(factor(tu_id, levels = unique(tu_id))))
  mat = clr_matrix(expression %>% filter(Geneid %in% locus$Geneid), drop_constant = FALSE)[, locus$Geneid, drop = FALSE]   # 00-utilities
  r = cor(mat, method = method)
  tiles = expand_grid(i = locus$k, j = locus$k) %>% filter(j > i) %>% mutate(r = r[cbind(i, j)])
  tu_shades = rep(c("grey88", "grey62", "grey40"), length.out = max(locus$tu))
  fill_scale = if (requireNamespace("scico", quietly = TRUE)) scico::scale_fill_scico(palette = "vik", limits = c(-1, 1), name = ifelse(method == "spearman", "rho", "r")) else
    scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c05621", limits = c(-1, 1), name = ifelse(method == "spearman", "rho", "r"))
  ggplot() +
    geom_tile(aes(x = j, y = i, fill = r), colour = "white", data = tiles) +
    { if (values) geom_text(aes(x = j, y = i, label = ifelse(round(r, digits) == 0, "0", str_remove(formatC(r, format = "f", digits = digits), "^0(?=\\.)|(?<=-)0(?=\\.)"))), size = 1.5, data = tiles) } +   # .7, -.3
    geom_tile(aes(x = k, y = k), fill = tu_shades[locus$tu], colour = "white", data = locus) +
    geom_text(aes(x = k, y = k, label = label), size = 1.5, colour = ifelse(locus$tu %% 3 == 0, "white", "black"), data = locus) +
    fill_scale +
    guides(fill = guide_colourbar(title.position = "left", title.vjust = 0.9)) +
    scale_y_reverse() +
    coord_equal() +
    labs(title = title, caption = "Diagonal: genes by TU") +
    theme_void() +
    theme(text = element_text(size = 6), plot.title = element_text(size = 6, hjust = 0), plot.caption = element_text(size = 5, hjust = 0, colour = "grey30"),
          legend.position = "bottom", legend.key.height = unit(1.5, "mm"), legend.key.width = unit(4, "mm"))
}
