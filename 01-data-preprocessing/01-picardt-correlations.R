# The goal of this script is to compute the gene x gene co-expression of the Picard-T dataset, for each strain, across
# conditions rather than runs: the replicate runs of a condition are averaged (they are not independent samples), and
# the correlations are computed across the conditions (by each analysis, from the tables written here; no growth phase
# adjustment: the AT adjustment of 00-utilities, where an analysis uses it, is applied there). The
# outputs are the shared input of all the co-expression analyses (TUs, defense islands, vignettes, TF priors).
#
# Outputs (output_dir: preprocessing_dir, outside results/; the summary in summary_dir: results/tables/):
#   E.COLI-PICARDT-CONDITION-CLR.tsv.gz : per strain, condition and gene, the mean CLR of the replicate runs, and whether
#                                         the gene enters the correlations (in_correlations: no missing value, non-zero
#                                         variance across the conditions)
#   E.COLI-PICARDT-RUN-CLR.tsv.gz       : per strain, run and gene, the CLR of the QC-passed runs with their condition
#                                         and phase (correlations across runs, as in the preprint; 00-utilities
#                                         picardt_expression)
#   E.COLI-PICARDT-CONDITIONS.tsv       : per strain, number of runs, conditions, phases and degrees of freedom (df for
#                                         conditions; df_runs = n_runs - 2 for runs, anti-conservative)
#
# Significance of a correlation r in a strain (df from E.COLI-PICARDT-CONDITIONS.tsv, = n_conditions - 2):
#   p = 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df)
#   standard error on the Fisher scale = 1 / sqrt(df - 1), e.g. r +/- 1 s.e. = tanh(atanh(r) +/- 1 / sqrt(df - 1))

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

transcripto_table = picardt_runs_table
curation = read_curated(ss = suppl_table_2_ss, sheet = "Pangenome-based curation") %>%
  select(run_accession, reference = cluster_strain, qc_level)
qc_levels = c("good", "okay")

output_dir = preprocessing_dir       # 00-utilities: the large tables, outside results/
summary_dir = tables_dir    # 00-utilities: the summary (qc_dir there is the exploratory figures)

run_name_pattern = "^B[^-]+-M[^-]+-R[^-]+-[^-]+$"   # B{strain}-M{medium}-R{replicate}-{phase} (00-utilities picardt_strain_codes)

# Load input data -----

expression = read_tsv(transcripto_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE) %>%
  inner_join(curation %>% filter(qc_level %in% qc_levels), by = c("reference", "run_accession"))

# All run names must follow the pattern, otherwise their replicates would not be grouped into conditions
bad_runs = expression %>% distinct(reference, run_accession) %>% filter(!str_detect(run_accession, run_name_pattern))
if (nrow(bad_runs) > 0) { print(bad_runs, n = 50); stop("run names not matching run_name_pattern") }

# Process the input data -----

# Condition = run name without the replicate, with the code of the run's strain: B{strain}-M{medium}-{phase}; the runs
# reassigned by the curation (swaps) become replicates of their medium and phase in their strain (00-utilities)
expression = expression %>%
  mutate(condition = picardt_condition(run_accession, reference),
         phase = str_extract(run_accession, "[^-]+$"))
reassigned = expression %>% distinct(reference, run_accession, condition) %>% filter(str_extract(run_accession, "^B[^-]+") != str_extract(condition, "^B[^-]+"))
message(nrow(reassigned), " runs reassigned by the curation, replicates of their medium and phase in their strain:"); print(reassigned, n = 50)
assertthat::assert_that(all(expression %>% group_by(reference) %>% summarize(n = n_distinct(str_extract(condition, "^B[^-]+"))) %>% pull(n) == 1), msg = "Well, a strain has two codes")
condition_clr = expression %>%
  group_by(reference, condition, phase, Geneid) %>%
  summarize(clr = mean(clr), n_runs = n(), .groups = "drop")

# Per strain: conditions x genes matrix; the genes with NA or no variance are left out of the correlations
strains = sort(unique(condition_clr$reference))

conditions = tibble()
adjusted = tibble()
for (s in strains){
  wide = condition_clr %>%
    filter(reference == s) %>%
    pivot_wider(id_cols = c(condition, phase, n_runs), names_from = Geneid, values_from = clr) %>%
    arrange(condition)
  mat = as.matrix(wide %>% select(-condition, -phase, -n_runs))
  rownames(mat) = wide$condition
  ok = !apply(is.na(mat), 2, any) & (apply(mat, 2, sd) > 0)
  mat = mat[, ok, drop = FALSE]

  conditions = bind_rows(conditions, tibble(reference = s, n_runs = sum(wide$n_runs), n_conditions = nrow(mat),
                                            n_phases = n_distinct(wide$phase), n_genes = ncol(mat)))
  adjusted = bind_rows(adjusted, tibble(reference = s, Geneid = colnames(mat), in_correlations = TRUE))
  message(sprintf("  %s: %d runs in %d conditions, %d genes", s, sum(wide$n_runs), nrow(mat), ncol(mat)))
}

conditions = conditions %>% mutate(df = n_conditions - 2, df_runs = n_runs - 2)
conditions %>% print(n = 20)

condition_clr = condition_clr %>%
  left_join(adjusted, by = c("reference", "Geneid")) %>%
  mutate(in_correlations = coalesce(in_correlations, FALSE))   # FALSE for genes left out of the correlations

# Write the tables -----

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE); dir.create(summary_dir, showWarnings = FALSE, recursive = TRUE)
condition_clr %>% select(reference, condition, phase, n_runs, Geneid, clr, in_correlations) %>%
  write_tsv(file.path(output_dir, "E.COLI-PICARDT-CONDITION-CLR.tsv.gz"))
expression %>% select(reference, run_accession, condition, phase, Geneid, clr) %>%
  write_tsv(file.path(output_dir, "E.COLI-PICARDT-RUN-CLR.tsv.gz"))
conditions %>% write_tsv(file.path(summary_dir, "E.COLI-PICARDT-CONDITIONS.tsv"))
