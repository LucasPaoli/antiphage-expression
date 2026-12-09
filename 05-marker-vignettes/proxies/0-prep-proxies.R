# The goal of this script is to rank the physiological axes that the vignettes test one at a time (competing proxies;
# the figure opening the H-NS vignette, figure-proxies.R): growth phase, growth (ribosomal markers), SOS, quorum
# sensing, the stress sigma factors RpoS, RpoH and RpoE, and the AT-rich genes (H-NS-silenced DNA). The proxies are
# correlated with each other (overnight cultures: higher SOS markers, lower ribosomal markers), so a defense system that
# follows one of them follows the others. For each defense system, which proxy still explains its expression once the
# others are known?
#
# Picard-T runs (every QC-passed run, ~33 per strain: more points than the 12-14 conditions for 8 proxies; replicate
# runs are not independent, so R2 are compared with genes of the same runs rather than tested), raw CLR, strain by strain:
#   proxies : growth phase (1 for overnight runs, 0 for exponential), and the median CLR of the markers of each vignette
#             (read from the vignettes' outputs, the genes they used per strain: 07 growth, 08 QS, 10 SOS, 06 sigma
#             factors), and the AT-rich profile (median CLR of the non-defense genes of GC decile 1, as the AT adjustment)
#   response: each defense system (median CLR of its genes) and, as background, every non-defense gene outside the
#             proxies' markers
#   linear models (least squares) of the response on all proxies, and without each proxy in turn:
#     r, r2       : correlation with the proxy alone (as in the vignettes, runs instead of conditions)
#     unique_r2   : R2 of all proxies minus R2 without the proxy (variance only this proxy explains)
#     full_r2     : R2 of all proxies (and adjusted R2); shared variance = full_r2 minus the sum of unique_r2
#   percentiles : each system's r2 and unique_r2 among the background genes of its strain; per proxy, the median
#                 percentile of the systems and a Wilcoxon signed-rank test of the percentiles against 50
# An observational ranking: a proxy with unique variance is a better candidate mechanism than one whose association is
# shared with the others, not a demonstrated cause (the SOS induction experiment, 05-marker-vignettes/sos, is the causal test).
#
# Output: 06-at-rich-silencing/hns-knockouts/suppl-11-proxies.xlsx, one sheet per table, read by figure-proxies.R
#   proxy_genes        : the genes of each proxy per strain
#   proxy_correlations : per strain, r between the proxies across runs
#   proxy_systems      : per strain, defense system and proxy: r, r2, unique_r2, full_r2, percentiles among the genes
#   proxy_background   : the same for non-defense genes, subsampled for display (percentiles use all genes)
#   proxy_summary      : per proxy, medians across systems and the test of the percentiles

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

proxies_file = paste0(tables_dir, "suppl-11-proxies.xlsx")   # output: one sheet per table
proxy_sources = tribble(~proxy, ~file, ~sheet, ~marker,   # the marker genes of each vignette, as used per strain
  "Growth (ribosomal)", "suppl-08-growth.xlsx", "growth_markers", NA,          # 0-prep-growth.R
  "SOS", "suppl-07-sos.xlsx", "sos_markers", NA,                               # 0-prep-sos.R
  "QS", "suppl-06-qs.xlsx", "qs_markers", NA,                                  # 0-prep-qs.R
  "RpoS", "suppl-10-sigma-factors.xlsx", "sigma_markers", "RpoS",   # stationary phase and general stress (0-prep-sigma-factors.R)
  "RpoH", "suppl-10-sigma-factors.xlsx", "sigma_markers", "RpoH",   # heat shock
  "RpoE", "suppl-10-sigma-factors.xlsx", "sigma_markers", "RpoE")   # envelope stress
              # the other sigma factors of the sigma vignette (RpoN, FliA, FecI: nitrogen, flagella, iron) are specific
              # regulons rather than physiological axes, and 8 proxies are already many for ~33 runs
proxy_levels = c("Growth phase (overnight)", proxy_sources$proxy, "AT-rich genes")
n_background_display = 300   # background genes per strain kept for display
set.seed(1)

r2_of = function(X, Y, statistic = "r.squared"){
  # R2 (statistic = "adj.r.squared": adjusted R2) of the least-squares fit of every column of Y on the columns of X,
  # with an intercept. lm takes a matrix response and fits every column in one model, and summary() reports both for
  # each of them
  set_names(map_dbl(summary(lm(Y ~ X)), statistic), colnames(Y))
}

# Load input data -----

runs = picardt_expression("runs")   # 00-utilities
defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>% distinct(reference, defense_system, Geneid)
gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE) %>% filter(dataset == "Picard-T") %>% select(genome, Geneid, gc)
proxy_genes = pmap_dfr(proxy_sources, function(proxy, file, sheet, marker){
  genes = read_result_table(paste0(tables_dir, file), sheet) %>% filter(dataset == "Picard-T")
  if (!is.na(marker)) genes = genes %>% filter(sigma_factor == marker)
  genes %>% distinct(reference = genome, Geneid) %>% mutate(proxy = proxy)
})

# Proxies and models, strain by strain -----

systems_out = list(); background_out = list(); correlations_out = list(); genes_out = list()
for (s in sort(unique(runs$reference))){
  expression = runs %>% filter(reference == s)
  mat = clr_matrix(expression %>% select(sample, Geneid, clr))
  phase = expression %>% distinct(sample, phase) %>% deframe()
  strain_defense = defenses %>% filter(reference == s, Geneid %in% colnames(mat))
  if (nrow(strain_defense) == 0) next
  groups = proxy_genes %>% filter(reference == s, Geneid %in% colnames(mat), !Geneid %in% strain_defense$Geneid) %>% { split(.$Geneid, .$proxy) }
  groups[["AT-rich genes"]] = at_rich_genes(gene_gc %>% filter(genome == s), colnames(mat), strain_defense$Geneid)   # 00-utilities
  groups = groups[lengths(groups) > 0]
  X = cbind("Growth phase (overnight)" = as.numeric(phase[rownames(mat)] == "ON"), profiles(mat, groups))
  X = X[, intersect(proxy_levels, colnames(X)), drop = FALSE]
  X = X[, apply(X, 2, sd) > 0, drop = FALSE]
  missing = setdiff(proxy_levels, colnames(X))
  if (length(missing) > 0) message("  ", s, ": no ", paste(missing, collapse = ", "))

  systems = split(strain_defense$Geneid, strain_defense$defense_system)
  background = setdiff(colnames(mat), c(strain_defense$Geneid, unlist(groups)))
  Y = cbind(profiles(mat, systems), mat[, background, drop = FALSE])
  kind = rep(c("defense system", "gene"), c(length(systems), length(background)))

  full = r2_of(X, Y)
  full_adj = r2_of(X, Y, "adj.r.squared")
  long = map_dfr(colnames(X), function(p){
    tibble(response = colnames(Y), kind = kind, proxy = p, r = as.vector(cor(X[, p], Y)),
           unique_r2 = full - if (ncol(X) > 1) r2_of(X[, setdiff(colnames(X), p), drop = FALSE], Y) else 0)
  }) %>%
    mutate(r2 = r^2, full_r2 = full[response], n_runs = nrow(X), n_proxies = ncol(X),
           full_adj_r2 = full_adj[response], reference = s, .before = 1) %>%
    group_by(proxy) %>%   # percentiles among the background genes of the strain
    mutate(r2_percentile = 100 * ecdf(r2[kind == "gene"])(r2),
           unique_r2_percentile = 100 * ecdf(unique_r2[kind == "gene"])(unique_r2)) %>% ungroup()

  systems_out[[s]] = long %>% filter(kind == "defense system") %>% rename(defense_system = response) %>% select(-kind)
  keep = sample(background, min(n_background_display, length(background)))
  background_out[[s]] = long %>% filter(kind == "gene", response %in% keep) %>% rename(Geneid = response) %>% select(-kind)
  cx = cor(X)
  correlations_out[[s]] = as_tibble(cx, rownames = "proxy_1") %>% pivot_longer(-proxy_1, names_to = "proxy_2", values_to = "r") %>% mutate(reference = s, .before = 1)
  genes_out[[s]] = tibble(reference = s, proxy = names(groups), n_genes = lengths(groups), genes = map_chr(groups, paste, collapse = ","))
  message(sprintf("  %s: %d runs, %d proxies, %d defense systems, %d background genes", s, nrow(X), ncol(X), length(systems), length(background)))
}

proxy_systems = bind_rows(systems_out) %>% mutate(proxy = factor(proxy, levels = proxy_levels)) %>% arrange(reference, defense_system, proxy) %>% mutate(proxy = as.character(proxy))
proxy_background = bind_rows(background_out)
proxy_correlations = bind_rows(correlations_out)

# Summary per proxy: does it explain defense systems more than genes, alone and once the others are known?
signed_rank_p = function(x) if (sum(!is.na(x)) < 3) NA_real_ else suppressWarnings(wilcox.test(x, mu = 50)$p.value)
proxy_summary = proxy_systems %>%
  group_by(proxy) %>%
  summarize(n_systems = n(), median_r = median(r), share_negative = mean(r < 0), median_r2 = median(r2), median_unique_r2 = median(unique_r2),
            median_r2_percentile = median(r2_percentile), p_r2 = signed_rank_p(r2_percentile),
            median_unique_r2_percentile = median(unique_r2_percentile), p_unique_r2 = signed_rank_p(unique_r2_percentile), .groups = "drop") %>%
  left_join(proxy_background %>% group_by(proxy) %>% summarize(genes_median_r2 = median(r2), genes_median_unique_r2 = median(unique_r2)), by = "proxy") %>%
  left_join(proxy_systems %>% group_by(reference, defense_system) %>% slice_max(unique_r2, n = 1, with_ties = FALSE) %>% ungroup() %>%
              count(proxy, name = "n_systems_top"), by = "proxy") %>%
  mutate(n_systems_top = replace_na(n_systems_top, 0L), p_r2_adjusted = p.adjust(p_r2, "BH"), p_unique_r2_adjusted = p.adjust(p_unique_r2, "BH"),
         proxy = factor(proxy, levels = proxy_levels)) %>% arrange(proxy) %>% mutate(proxy = as.character(proxy))
print(proxy_summary, width = 250)
proxy_correlations %>% filter(proxy_1 < proxy_2) %>% group_by(proxy_1, proxy_2) %>% summarize(median_r = round(median(r), 2), .groups = "drop") %>%
  arrange(desc(abs(median_r))) %>% print(n = 12)
proxy_systems %>% distinct(reference, defense_system, full_r2, full_adj_r2) %>% summarize(median_full_r2 = median(full_r2), median_full_adj_r2 = median(full_adj_r2)) %>% print()

# Write the tables -----

tables = list(proxy_genes = bind_rows(genes_out), proxy_correlations = proxy_correlations, proxy_systems = proxy_systems,
              proxy_background = proxy_background, proxy_summary = proxy_summary)
map_int(tables, nrow)
dir.create(dirname(proxies_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, proxies_file)   # 00-utilities: tables of 1M+ rows as tsv.gz
