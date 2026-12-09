# The goal of this script is to recompute every number the Results quote, from the tables the pipeline has already
# written: it reruns nothing and reads no raw data. One section per claim, each printing the value as published and the
# value as the tables hold it, so that the two can be compared line by line when the text is revised.
#
# A claim whose table is not there prints a line naming the table and the script that writes it, and nothing else: a
# number is either computed here or absent, never carried over from the text. The closing section lists what was
# missing, which is also the list of scripts to run to check the rest.
#
# Four kinds of claim are deliberately not here, because no table of this pipeline holds them:
#   - the design of the experiment (15 strains, six media, two phases, three replicates) and the strain counts
#   - the manual groupings of Figure 4D's candidates (phage-associated, uncharacterised HTH, no annotated domain): the
#     products they group are printed instead
#   - numbers from the published spatial study that are quoted as that study reports them (its own significance)
#   - Suppl. Table X of the CRISPR assay batches, which is a curated Sheet and not a computed table
#
# Input: the result tables under output_root (00-utilities/utilities.R)
# Output: this report on stdout. Rscript 00-utilities/print-statistics.R > results/08-figures/statistics.txt

suppressMessages(library(tidyverse))
source(here::here("00-utilities/utilities.R"))

# Where the tables are -----

# Every result table of the pipeline is in tables_dir (00-utilities), so each one is named here by its file and the
# script that writes it, which is also what a missing table reports
cbass_file = paste0(tables_dir, "suppl-03b-cbass-pairs.xlsx")
genesets_file = paste0(tables_dir, "GENE-SETS.xlsx")
sos_file = paste0(tables_dir, "suppl-07-sos.xlsx")
hns_file = paste0(tables_dir, "main-03ilm-hns-knockouts.xlsx")
proxies_file = paste0(tables_dir, "suppl-11-proxies.xlsx")
sigma_file = paste0(tables_dir, "suppl-10-sigma-factors.xlsx")
vignettes_file = paste0(tables_dir, "main-03jn-salt.xlsx")
islands_file = paste0(tables_dir, "main-04bcd-islands.xlsx")
homologs_file = paste0(tables_dir, "suppl-16-homologs.xlsx")
defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")
pair_correlations_table = paste0(tables_dir, "E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz")
imodulons_correlations_file = paste0(tables_dir, "main-02de-imodulons-correlations.xlsx")
imodulons_summary_file = paste0(tables_dir, "main-04i-imodulons-regulation-summary.xlsx")
figure1_picardt_file = paste0(tables_dir, "main-01fgh-picardt-genomes.xlsx")
figure1_imodulons_file = paste0(tables_dir, "main-01bcd-imodulons-genomes.xlsx")
figure2_file = paste0(tables_dir, "main-02abc-picardt-expression.xlsx")
figure3_examples_file = paste0(tables_dir, "main-03abcdef-examples.xlsx")
figure3g_file = paste0(tables_dir, "main-03g-deseq2.xlsx")
spatial_file = paste0(tables_dir, "main-03h-spatial.xlsx")
figure5_file = paste0(tables_dir, "main-05ab-crispr-expression.xlsx")
crispr_file = paste0(tables_dir, "main-05c-crispr-interference.xlsx")

# Helpers -----

missing = character(0)   # the tables a claim needed and did not find, listed at the end

reported = character(0)   # the absent tables already named under the claim being printed

claim = function(id, what, published){
  # the header of a section: where the claim is made, what it says, and the number as the manuscript prints it
  reported <<- character(0)
  cat(sprintf("\n--- %s | %s\n    as published: %s\n", id, what, published))
}

absent = function(file, written_by){
  # a claim that cannot be computed names its table and the script that writes it, and prints no number; a claim that
  # needs two sheets of the same absent table says so once
  if (!file %in% reported) cat(sprintf("    not computed: %s is not there (written by %s)\n",
                                       str_remove(file, fixed(output_root)), written_by))
  reported <<- union(reported, file)
  missing <<- union(missing, sprintf("%-58s %s", str_remove(file, fixed(output_root)), written_by))
  invisible(NULL)
}

sheet = function(file, sheet_name, written_by, needs = character()){
  # one sheet of a result table, or NULL and a note: every section guards on the value, so a missing table skips its
  # own claim and leaves the rest of the report intact. needs: the columns the claim reads, checked here for the same
  # reason. A sheet written with p.value where the claim asked for p_value stopped this script at the Figure 3H claim
  # and the 22 claims after it were never printed, which is what this argument is for
  if (!file.exists(file)) return(absent(file, written_by))
  if (!sheet_name %in% readxl::excel_sheets(file)) {
    cat(sprintf("    not computed: %s has no sheet '%s' (written by %s)\n",
                str_remove(file, fixed(output_root)), sheet_name, written_by))
    missing <<- union(missing, sprintf("%-58s %s",
                                       paste0(str_remove(file, fixed(output_root)), " (no sheet '", sheet_name, "')"),
                                       written_by))
    return(invisible(NULL))
  }
  out = read_result_table(file, sheet_name)
  absent_columns = setdiff(needs, names(out))
  if (length(absent_columns) > 0) {
    cat(sprintf("    not computed: %s sheet '%s' has no %s (written by %s)\n", str_remove(file, fixed(output_root)),
                sheet_name, paste(absent_columns, collapse = ", "), written_by))
    return(NULL)
  }
  out
}

table_file = function(file, written_by){
  # a tsv table rather than a sheet of an xlsx
  if (!file.exists(file)) return(absent(file, written_by))
  read_tsv(file, show_col_types = FALSE)
}

show = function(x, n = 30) print(x, n = n, width = 230)

fold = function(log2fc) 2^abs(log2fc)   # a log2 fold change as the fold change the text quotes

# =============================================================================================================
# Figure 1: the two datasets
# =============================================================================================================

cat("\n\n==================== Figure 1: the datasets ====================\n")

claim("abstract, Fig. 1A", "samples and species of the iModulons database",
      "around 4,000 publicly available RNA-seq samples from 11 prokaryotic species")
im_genes = table_file(paste0(tables_dir, "IMODULONS-GENE-SUMMARY.tsv.gz"), "04-imodulons/0-prep-imodulons.R")
if (!is.null(im_genes))
  im_genes %>%
    group_by(reference) %>% summarize(genes = n(), samples = max(n_samples), .groups = "drop") %>%
    summarize(species = n(), samples = sum(samples), genes = sum(genes)) %>% show()

claim("Fig. 1I, Methods", "samples of the Picard-T dataset and how many passed QC",
      "540 samples, of which 500 passed quality control")
conditions = table_file(paste0(tables_dir, "E.COLI-PICARDT-CONDITIONS.tsv"), "01-data-preprocessing/01-picardt-correlations.R")
if (!is.null(conditions))
  conditions %>%
    summarize(strains = n(), runs_passing_qc = sum(n_runs), conditions = sum(n_conditions),
              designed = n() * 6 * 2 * 3) %>% show()   # designed: the six media, two phases and three replicates

claim("Fig. 1C,D", "defense systems and types of the 11 iModulons genomes",
      "79 antiviral systems across 42 types")
im_systems = sheet(figure1_imodulons_file, "systems", "04-imodulons/figure-1-imodulons-genomes.R")
im_types = sheet(figure1_imodulons_file, "types", "04-imodulons/figure-1-imodulons-genomes.R")
if (!is.null(im_systems) && !is.null(im_types))
  cat(sprintf("    computed:     %d systems across %d types, in %d genomes\n",
              sum(as_number(im_systems$n_defenses)), nrow(im_types), n_distinct(im_systems$reference)))

claim("Fig. 1G,H", "defense systems and types of the 15 Picard-T genomes",
      "144 antiviral systems spanning 53 types")
pt_systems = sheet(figure1_picardt_file, "systems", "08-figures/figure-1/figure-1fgh-picardt-genomes.R")
pt_types = sheet(figure1_picardt_file, "types", "08-figures/figure-1/figure-1fgh-picardt-genomes.R")
if (!is.null(pt_systems) && !is.null(pt_types))
  cat(sprintf("    computed:     %d systems across %d types, in %d genomes\n",
              sum(as_number(pt_systems$n_defenses)), nrow(pt_types), n_distinct(pt_systems$reference)))

claim("abstract", "the two datasets together",
      "219 antiviral systems across 94 subtypes")
# The subtypes of the two datasets overlap (R-M type I is one subtype in both), so the total is the union and not the
# sum: the per-dataset table gives the sum, the gene tables give the union
dataset_numbers = table_file(paste0(tables_dir, "dataset-numbers.tsv"), "04-imodulons/figure-imodulons.R")
if (!is.null(dataset_numbers)) {
  show(dataset_numbers)
  cat(sprintf("    sum over the datasets: %d systems, %d types, %d subtypes\n",
              sum(dataset_numbers$defense_systems), sum(dataset_numbers$defense_types), sum(dataset_numbers$defense_subtypes)))
}
pt_genes = sheet(figure2_file, "gene_summary", "08-figures/figure-2/figure-2adf-picardt-expression.R")
if (!is.null(pt_genes) && !is.null(im_genes)) {
  both = bind_rows(pt_genes %>% transmute(dataset = "Picard-T", reference, defense_system, defense_type, defense_subtype),
                   im_genes %>% transmute(dataset = "iModulons", reference, defense_system, defense_type, defense_subtype)) %>%
    filter(!is.na(defense_system))
  cat(sprintf("    union over the datasets: %d types, %d subtypes (systems are per genome, so their count is the sum)\n",
              n_distinct(both$defense_type), n_distinct(both$defense_subtype)))
  # The systems encoded (the Figure 1 counts) and the systems measured are not the same number: a system is measured
  # when at least one of its genes is in the expression matrix of its genome, which is what the gene tables hold
  both %>%
    group_by(dataset) %>%
    summarize(genomes = n_distinct(reference), systems_with_expression = n_distinct(paste(reference, defense_system)),
              types = n_distinct(defense_type), subtypes = n_distinct(defense_subtype), defense_genes = n(),
              .groups = "drop") %>% show()
  cat(sprintf("    systems with expression in both datasets: %d, over %d types and %d subtypes\n",
              n_distinct(paste(both$dataset, both$reference, both$defense_system)),
              n_distinct(both$defense_type), n_distinct(both$defense_subtype)))
}

claim("Fig. 1J", "defense systems with expression data in the Picard-T dataset",
      "the 141 defense systems")
if (!is.null(pt_genes))
  pt_genes %>% filter(!is.na(defense_system)) %>%
    summarize(systems_with_expression = n_distinct(defense_system), defense_genes = n(),
              strains = n_distinct(reference)) %>% show()

# =============================================================================================================
# Figure 2: expression levels and variability
# =============================================================================================================

cat("\n\n==================== Figure 2: expression levels ====================\n")

claim("Fig. 2A,B", "the reference gene sets that place the CLR scale",
      "ribosomal proteins top 5% with CLR above 4; the lac operon bottom 20% with CLR below -2; ftsYEX top 25% with CLR 1.1-1.8; defense genes bottom 50% with a median CLR below 0")
reference_sets = sheet(figure2_file, "reference_sets", "08-figures/figure-2/figure-2adf-picardt-expression.R")
if (!is.null(reference_sets)) show(reference_sets)
if (!is.null(pt_genes))
  # the same per gene rather than per set, as the panel draws it: the quartiles of the rank percentile and of the CLR
  pt_genes %>% filter(!is.na(reference_set)) %>%
    group_by(reference_set) %>%
    summarize(genes = n(), q1_top_percent = quantile(as_number(top_percent), 0.25),
              median_top_percent = median(as_number(top_percent)), q3_top_percent = quantile(as_number(top_percent), 0.75),
              q1_clr = quantile(as_number(median_clr), 0.25), median_clr = median(as_number(median_clr)),
              q3_clr = quantile(as_number(median_clr), 0.75), .groups = "drop") %>% show()

claim("Fig. 2B", "the ranked expression of defense genes in each of the 15 strains",
      "consistent in the 15 E. coli strains (second quartile)")
if (!is.null(pt_genes))
  pt_genes %>% filter(!is.na(defense_system)) %>%
    group_by(reference) %>%
    summarize(defense_genes = n(), median_top_percent = median(as_number(top_percent)),
              quartile_of_the_median = ceiling(median(as_number(top_percent)) / 25), .groups = "drop") %>% show()

claim("Fig. 2D", "the same across the 11 species of the iModulons database",
      "second and third quartile, with the exception of P. aeruginosa PA14 whose two systems are in the top 25%")
if (!is.null(im_genes))
  im_genes %>% filter(!is.na(defense_system)) %>%
    group_by(reference) %>%
    summarize(systems = n_distinct(defense_system), defense_genes = n(),
              median_rank_percent = median(as_number(median_rank_percent)),
              quartile_of_the_median = ceiling(median(as_number(median_rank_percent)) / 25), .groups = "drop") %>%
    arrange(median_rank_percent) %>% show()

claim("Fig. 2C", "the dynamic range of the defense genes of the Picard-T dataset",
      "all defense genes had a maximum fold change of at least two (log2FC>=1) and 96% of them of at least four (log2FC>=2); a type II R-M restriction enzyme of ECOR-44 above 800 fold")
if (!is.null(pt_genes)) {
  pt_genes %>% filter(!is.na(defense_system)) %>% mutate(log2fc = as_number(log2fc)) %>%
    summarize(defense_genes = n(), share_above_2_fold = mean(log2fc >= 1), share_above_4_fold = mean(log2fc >= 2),
              median_fold = fold(median(log2fc)), max_log2fc = max(log2fc), max_fold = fold(max(log2fc))) %>% show()
  cat("    the three largest fold changes:\n")
  pt_genes %>% filter(!is.na(defense_system)) %>% mutate(log2fc = as_number(log2fc)) %>%
    slice_max(log2fc, n = 3) %>%
    transmute(reference, Geneid, gene_name, defense_type, log2fc, fold = fold(log2fc)) %>% show()
}

claim("Fig. 2E", "the same across the iModulons database",
      "all defense genes displaying at least a two fold change (log2FC>=1)")
if (!is.null(im_genes))
  im_genes %>% filter(!is.na(defense_system)) %>% mutate(log2fc = as_number(log2fc)) %>%
    summarize(defense_genes = n(), share_above_2_fold = mean(log2fc >= 1), share_above_4_fold = mean(log2fc >= 2),
              median_fold = fold(median(log2fc)), max_fold = fold(max(log2fc))) %>% show()

claim("Fig. 2C,E", "the dynamic range of defense genes against all genes",
      "the maximum fold change distribution was not significantly different between defense genes and all genes across both datasets (p > 0.05, Wilcoxon test, two-sided, FDR-corrected)")
# One test per genome, defense genes against the other genes of the same genome, then corrected across the genomes of
# both datasets together, as the text reports one correction
dynamic_range_test = function(x, label, rank_column)
  x %>%
    mutate(log2fc = as_number(log2fc), defense = !is.na(defense_system)) %>%
    group_by(dataset = label, genome = reference) %>%
    filter(any(defense), any(!defense)) %>%
    summarize(n_defense = sum(defense), n_other = sum(!defense),
              median_log2fc_defense = median(log2fc[defense]), median_log2fc_other = median(log2fc[!defense]),
              p = wilcox.test(log2fc[defense], log2fc[!defense], exact = FALSE)$p.value, .groups = "drop")
range_tests = bind_rows(if (!is.null(pt_genes)) dynamic_range_test(pt_genes, "Picard-T"),
                        if (!is.null(im_genes)) dynamic_range_test(im_genes, "iModulons"))
if (nrow(range_tests) > 0) {
  range_tests = range_tests %>% mutate(q_BH = p.adjust(p, method = "BH"))
  show(range_tests, n = 40)
  cat(sprintf("    genomes with q < 0.05: %d of %d\n", sum(range_tests$q_BH < 0.05), nrow(range_tests)))
}

claim("Fig. 2C", "the dynamic range of defense genes against the genome, as the panel tests it",
      "the panel's own strata")
dynamic_range = sheet(figure2_file, "dynamic_range", "08-figures/figure-2/figure-2adf-picardt-expression.R")
if (!is.null(dynamic_range)) show(dynamic_range)

# =============================================================================================================
# Figure 2: transcription units
# =============================================================================================================

cat("\n\n==================== Figure 2: transcription units ====================\n")

claim("Fig. 2F", "the transcription-unit structure of the multi-gene defense systems",
      "of the 100 defense systems with more than one gene, 82 are transcribed as a single unit while 18 are split into several units, mostly on the same strand (12/18)")
tu_systems = sheet(defense_tus_file, "systems", "02-transcriptional-units/04-defense-tu-tables.R")
if (!is.null(tu_systems)) {
  tu_systems %>% count(tu_structure, name = "systems") %>% show()
  tu_systems %>%
    summarize(systems = n(), multi_gene = sum(as.logical(multi_gene)),
              single_tu = sum(as.logical(multi_gene) & as_number(n_tus) == 1),
              split = sum(as.logical(multi_gene) & as_number(n_tus) > 1),
              split_same_strand = sum(as.logical(multi_gene) & as_number(n_tus) > 1 & as_number(n_strands) == 1)) %>% show()
}

claim("Suppl. Fig. 2", "the predicted promoters and ribosome binding sites of the defense TUs",
      "stronger-than-average predicted promoters (65th percentile, p = 9x10-6) and not translated less efficiently than the rest of the genome (57th percentile, p = 0.001)")
tus = sheet(defense_tus_file, "tus", "02-transcriptional-units/04-defense-tu-tables.R")
if (!is.null(tus))
  # the percentiles are taken within each genome by the script that writes them, so a median of 50 is a TU like any
  # other and the one-sample signed rank test asks whether the defense TUs sit above that
  tus %>%
    mutate(defense_tu = as.logical(defense_tu)) %>%
    pivot_longer(c(promoter_tx_percentile, ostir_tir_percentile), names_to = "score", values_to = "percentile") %>%
    mutate(percentile = as_number(percentile)) %>%
    filter(!is.na(percentile)) %>%
    group_by(score, defense_tu) %>%
    summarize(tus = n(), median_percentile = median(percentile),
              p_against_50 = wilcox.test(percentile, mu = 50, exact = FALSE)$p.value, .groups = "drop") %>% show()

claim("Fig. 2G", "the co-expression of defense gene pairs by transcription unit",
      "pairs of genes on the same defense TU are strongly co-expressed (median correlation 0.73, n = 384 pairs), pairs on different TUs much less; genes from different systems median 0.35")
pairs = table_file(pair_correlations_table, "02-transcriptional-units/05-defense-tu-correlations.R")
if (!is.null(pairs)) {
  shown_pairs = pairs %>% filter(samples == display_samples, method == figure2_method, adjustment == figure2_adjustment)
  cat(sprintf("    the option the panel draws: %s samples, %s, %s\n", display_samples, figure2_method, figure2_adjustment))
  shown_pairs %>%
    group_by(type) %>%
    summarize(pairs = n(), strains = n_distinct(reference), median_r = median(corr, na.rm = TRUE),
              q1_r = quantile(corr, 0.25, na.rm = TRUE), q3_r = quantile(corr, 0.75, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(median_r)) %>% show(n = 40)
}

claim("Fig. 2G", "cas3 on its own transcription unit",
      "cas3 is called on its own TU in six of the eight type I-E and I-F systems of the Picard-T dataset, and consistently exhibits significantly lower co-expression to the rest of the system (p = 0.04, paired Wilcoxon test)")
tu_genes_all = sheet(defense_tus_file, "genes", "02-transcriptional-units/04-defense-tu-tables.R")
if (!is.null(tu_genes_all) && !is.null(tu_systems)) {
  # cas3 by its annotation rather than by gene name: a strain whose annotation does not name the gene still carries the
  # Cas3 helicase/nuclease in defense_annotation
  cas_systems = tu_systems %>% filter(str_detect(replace_na(subtype, ""), "I-E|I-F"))
  cas3_genes = tu_genes_all %>%
    mutate(is_cas3 = str_detect(replace_na(paste(gene_name, defense_annotation, product), ""),
                                regex("cas3", ignore_case = TRUE)))
  # cas3 is on its own unit when no other gene of its system shares its TU
  cas3_alone = cas3_genes %>%
    semi_join(cas_systems, by = c("reference", "sys_id")) %>%
    group_by(reference, sys_id) %>%
    summarize(cas3_genes = sum(is_cas3), cas3_tu = paste(sort(unique(tu_id[is_cas3])), collapse = ","),
              genes_sharing_the_cas3_tu = sum(!is_cas3 & tu_id %in% tu_id[is_cas3]), .groups = "drop") %>%
    mutate(cas3_on_its_own_tu = cas3_genes > 0 & genes_sharing_the_cas3_tu == 0)
  cas_systems %>%
    select(reference, sys_id, subtype, n_genes, n_tus) %>%
    left_join(cas3_alone, by = c("reference", "sys_id")) %>% show(n = 20)
  cat(sprintf("    computed:     cas3 on its own TU in %d of the %d type I-E / I-F systems\n",
              sum(cas3_alone$cas3_on_its_own_tu), nrow(cas_systems)))
}
if (!is.null(pairs)) {
  # the paired test of the panel: within each system split across TUs, the pairs that include cas3 against the pairs
  # that do not, as the pair table labels them
  cas_types = shown_pairs %>% filter(str_detect(type, regex("cas", ignore_case = TRUE)))
  if (nrow(cas_types) > 0) {
    cas_types %>% group_by(type) %>%
      summarize(pairs = n(), systems = n_distinct(reference), median_r = median(corr, na.rm = TRUE), .groups = "drop") %>% show()
    per_system = cas_types %>%
      mutate(with_cas3 = str_detect(type, regex("cas3", ignore_case = TRUE))) %>%
      group_by(reference, with_cas3) %>% summarize(median_r = median(corr, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(names_from = with_cas3, values_from = median_r, names_prefix = "cas3_") %>%
      filter(!is.na(cas3_TRUE), !is.na(cas3_FALSE))
    if (nrow(per_system) > 1) {
      show(per_system)
      print(wilcox.test(per_system$cas3_TRUE, per_system$cas3_FALSE, paired = TRUE, exact = FALSE))
    }
  } else cat("    the pair table has no cas3 pair type under the drawn option\n")
}

claim("Fig. 2H", "the uncoupling within the type II CBASS of NILS08",
      "most genes were strongly correlated (0.84-0.98) except the Jab-domain containing gene (0.53-0.61)")
cbass = sheet(cbass_file, "correlations", "02-transcriptional-units/cbass-locus/03-suppl-figure-3b-cbass-pairs.R")
if (!is.null(cbass))
  cbass %>%
    mutate(r = as_number(r), jab = str_detect(paste(gene_x, gene_y), regex("jab", ignore_case = TRUE))) %>%
    group_by(version, with_the_Jab_gene = jab) %>%
    summarize(pairs = n(), min_r = min(r), median_r = median(r), max_r = max(r), .groups = "drop") %>% show()

claim("Fig. 2I", "the co-expression of defense gene pairs against the controls",
      "defense genes of the same system strongly co-expressed, similarly to genes of the same TU and more than random pairs of co-localised genes")
if (!is.null(pairs)) {
  # the distributions the panel compares, and the rank-sum tests between each category and the random-pair background
  categories = shown_pairs %>% group_by(type) %>% summarize(pairs = n(), median_r = median(corr, na.rm = TRUE), .groups = "drop")
  background = shown_pairs %>% filter(str_detect(type, regex("random", ignore_case = TRUE))) %>% pull(corr)
  if (length(background) > 0)
    shown_pairs %>%
      group_by(type) %>%
      summarize(pairs = n(), median_r = median(corr, na.rm = TRUE),
                p_against_random_pairs = wilcox.test(corr, background, exact = FALSE)$p.value, .groups = "drop") %>%
      mutate(q_BH = p.adjust(p_against_random_pairs, method = "BH")) %>%
      arrange(desc(median_r)) %>% show(n = 40)
  else show(categories, n = 40)
}

# =============================================================================================================
# Figure 3: environmental, physiological and spatial drivers
# =============================================================================================================

cat("\n\n==================== Figure 3: the drivers ====================\n")

claim("Fig. 3A-F", "the five differential-expression examples",
      "NILS44 type II R-M log2FC = 4.12 in LB + NaCl (A,B); NILS08 Hna log2FC = 1.70 at 20 C (C); ECOR-44 Zorya I log2FC = -2.22 in minimal medium (D); IAI46 PD-T4-3 log2FC = 2.06 at pH 5.25 (E); 536 Thoeris II log2FC = 3.01 overnight vs exponential (F)")
examples = sheet(figure3_examples_file, "examples", "08-figures/figure-3/figure-3abcdef-examples.R")
if (!is.null(examples))
  examples %>%
    transmute(panel, reference, defense_system, medium_label, comparison, n_genes,
              log2fc = as_number(log2fc), fold = fold(as_number(log2fc)), padj = as_number(padj)) %>%
    arrange(panel) %>% show()

claim("Fig. 3G, Suppl. Fig. 4", "the share of defense systems differentially expressed per condition",
      "on par with the overall proportion of differentially expressed genes for 7 of 10 condition-by-phase comparisons; minimal medium, lower temperature and overnight growth (4/6) significantly downregulate defense systems; LB + NaCl raises defense transcription above 30%")
figure3g = sheet(figure3g_file, "tests", "08-figures/figure-3/figure-3g-deseq2.R")
if (!is.null(figure3g)) {
  figure3g %>%
    transmute(comparison, medium, direction, systems = as_number(n), n_sig = as_number(n_sig),
              share = as_number(share), genes_share = as_number(genes_share),
              p_binomial = as_number(p_binomial), padj_binomial = as_number(padj_binomial), stars) %>%
    arrange(comparison, medium, direction) %>% show(n = 60)
  figure3g %>%
    mutate(across(c(share, genes_share, padj_binomial), as_number)) %>%
    group_by(comparison, medium) %>%
    summarize(any_direction_significant = any(padj_binomial < 0.05),
              down_significant = any(padj_binomial < 0.05 & direction == "down" & share > genes_share),
              up_significant = any(padj_binomial < 0.05 & direction == "up" & share > genes_share),
              max_share = max(share), .groups = "drop") %>%
    summarize(comparisons = n(), on_par = sum(!any_direction_significant),
              significant = sum(any_direction_significant), significantly_down = sum(down_significant),
              significantly_up = sum(up_significant)) %>% show()
  cat("    the comparisons whose defense share exceeds 30%:\n")
  figure3g %>% mutate(share = as_number(share)) %>% filter(share > 0.3) %>%
    transmute(comparison, medium, direction, share, genes_share = as_number(genes_share)) %>% show()
}

claim("Fig. 3H, Suppl. Fig. 5", "the spatial study reanalysed (Wang et al. 2023)",
      "four of the seven defense systems differentially expressed between planktonic and biofilm states (Lit and McrBC up, Hachiman and CRISPR-Cas down); Cas3, EcoKI, Hachiman, Lit and RnlAB with spatial patterns across the biofilm")
spatial = sheet(spatial_file, "plankto", "08-figures/figure-3/figure-3h-spatial.R",
                needs = c("system", "log2FC", "p_value"))
if (!is.null(spatial))
  spatial %>% transmute(system, log2FC = as_number(log2FC), fold = fold(as_number(log2FC)),
                        p_value = as_number(p_value)) %>% arrange(log2FC) %>% show()
patterns = sheet(spatial_file, "patterns", "08-figures/figure-3/figure-3h-spatial.R",
                 needs = c("system", "cluster"))
if (!is.null(patterns)) patterns %>% count(system, cluster, name = "genes") %>% show(n = 40)

claim("Suppl. Fig. 7", "the correlation of defense systems with SOS markers",
      "a median correlation of -0.23 across systems, negative for 69% of them (p = 2x10-5)")
sos = sheet(sos_file, "sos", "05-marker-vignettes/sos/0-prep-sos.R")
if (!is.null(sos)) {
  # the markers are the tightly LexA-repressed set (lexA, sulA, umuD, umuC, recN: sos_markers). The panel draws both
  # adjustments and both datasets, and the text quotes the unadjusted correlation over the Picard-T systems: that is the
  # one printed, named, and alone, so that the sheet cannot be read against a number the paper does not report
  cat("    as the text quotes it: raw, over the Picard-T systems\n")
  sos %>% shown_option() %>%
    mutate(corr = as_number(corr)) %>%
    filter(adjustment == "raw", dataset == "Picard-T") %>%
    summarize(systems = n(), genomes = n_distinct(genome), median_r = median(corr),
              share_negative = mean(corr < 0),
              p_against_0 = wilcox.test(corr, mu = 0, exact = FALSE)$p.value) %>% show()
}

claim("Suppl. Fig. 7", "the hydrogen peroxide induction of the SOS response",
      "a strong response of the LexA regulon in each of the four strains, yet none of their 43 defense systems changed expression")
sos_tests = sheet(sos_file, "sos_experiment_tests", "01-data-preprocessing/04-sos-experiment.R")
if (!is.null(sos_tests)) {
  sos_tests %>%
    transmute(reference, contrast, n_systems = as_number(n_systems), n_up = as_number(n_up), n_down = as_number(n_down),
              system_log2fc_min = as_number(system_log2fc_min), system_log2fc_max = as_number(system_log2fc_max),
              median_abs_log2fc_defense = as_number(median_abs_log2fc_defense),
              median_abs_log2fc_other = as_number(median_abs_log2fc_other),
              p_adjusted = as_number(p_adjusted)) %>% show()
  sos_tests %>% filter(str_detect(contrast, regex("h2o2|peroxide", ignore_case = TRUE))) %>%
    summarize(strains = n_distinct(reference), systems = sum(as_number(n_systems)),
              systems_up = sum(as_number(n_up)), systems_down = sum(as_number(n_down))) %>% show()
}
sos_markers_fc = sheet(sos_file, "sos_experiment_markers", "01-data-preprocessing/04-sos-experiment.R")
if (!is.null(sos_markers_fc))
  sos_markers_fc %>% mutate(log2fc = as_number(log2fc), padj = as_number(padj)) %>%
    group_by(reference, contrast) %>%
    summarize(marker_genes = n(), median_log2fc = median(log2fc), max_log2fc = max(log2fc),
              significant = sum(padj < 0.05, na.rm = TRUE), .groups = "drop") %>% show()

claim("Suppl. Fig. 10", "defense system expression against the alternative sigma factors",
      "no published value: the vignette became a supplementary figure in the revision, and none of the sigma-factor
      markers stood out in the model of Suppl. Fig. 11")
sigma_activity = sheet(sigma_file, "sigma_activity", "05-marker-vignettes/sigma-factors/0-prep-sigma-factors.R")
if (!is.null(sigma_activity))
  sigma_activity %>% shown_option() %>%
    mutate(corr = as_number(corr)) %>%
    group_by(sigma_factor, adjustment) %>%
    summarize(systems = n(), median_r = median(corr, na.rm = TRUE),
              share_positive = mean(corr > 0, na.rm = TRUE), .groups = "drop") %>%
    arrange(sigma_factor, adjustment) %>% show(n = 20)

claim("Suppl. Fig. 11", "the proxies of defense system expression",
      "AT-rich genes best explained defense system expression when accounting for the other proxies")
proxy_summary = sheet(proxies_file, "proxy_summary", "05-marker-vignettes/proxies/figure-proxies.R")
if (!is.null(proxy_summary))
  proxy_summary %>%
    transmute(proxy, systems = as_number(n_systems), median_r = as_number(median_r),
              median_r2 = as_number(median_r2), median_unique_r2 = as_number(median_unique_r2),
              median_unique_r2_percentile = as_number(median_unique_r2_percentile),
              p_unique_r2_adjusted = as_number(p_unique_r2_adjusted)) %>%
    arrange(desc(median_unique_r2)) %>% show()

# 3I: GC content of the defense systems against the rest of their genome. Each system's GC is converted to a percentile
# among the non-defense genes of its own genome, so genomes of different GC can be pooled; 50 = like any gene.
claim("Fig. 3I", "the GC content of the defense systems",
      "defense systems were AT-rich relative to other genes in their genome (GC content at the 11th percentile)")
gc_systems = sheet(hns_file, "gc_systems", "06-at-rich-silencing/hns-knockouts/figure-hns.R")
if (!is.null(gc_systems))
  gc_systems %>%
    mutate(across(c(gc, percentile), as_number)) %>%
    group_by(dataset) %>%
    summarize(n_systems = n(), median_gc = median(gc), median_percentile = median(percentile),
              below_20 = mean(percentile < 20),
              wilcox_p = wilcox.test(percentile, mu = 50, exact = FALSE)$p.value, .groups = "drop") %>% show()

# 3J: the response of the defense systems against the response of the AT-rich genes, one point per strain, condition
# and growth phase (the points of the panel), relative to LB 37 C.
claim("Fig. 3J", "the response of the defense systems against the response of the AT-rich genes",
      "their expression correlates with that of other AT-rich genes across the Picard-T conditions")
picard_systems = sheet(vignettes_file, "picard_systems", "06-at-rich-silencing/salt/figure-salt-vignettes.R")
picard_sets = sheet(vignettes_file, "picard_sets", "06-at-rich-silencing/salt/figure-salt-vignettes.R")
per_strain = NULL
if (!is.null(picard_systems) && !is.null(picard_sets)) {
  at_fc = picard_sets %>% mutate(log2fc = as_number(log2fc)) %>%
    filter(set_id %in% c(-1, -10)) %>%
    mutate(set = ifelse(set_id == -1, "AT-rich", "GC-rich")) %>%
    select(genome, set, phase, condition, log2fc) %>% spread(set, log2fc)
  per_strain = picard_systems %>% mutate(log2fc = as_number(log2fc)) %>%
    group_by(genome, condition, phase) %>% summarize(median_defense = median(log2fc), .groups = "drop") %>%
    inner_join(at_fc, by = c("genome", "condition", "phase"))
  print(cor.test(per_strain$`AT-rich`, per_strain$median_defense, method = "spearman", exact = FALSE))

  cat("\n    the same per growth phase and per condition (the points are not independent: the same strain contributes\n")
  cat("    one point per condition, so the pooled p above is anticonservative)\n")
  bind_rows(
    per_strain %>% group_by(split = "phase", level = phase),
    per_strain %>% group_by(split = "condition", level = condition)) %>%
    group_by(split, level) %>%
    summarize(n = n(), rho = cor(`AT-rich`, median_defense, method = "spearman"),
              p = cor.test(`AT-rich`, median_defense, method = "spearman", exact = FALSE)$p.value, .groups = "drop") %>%
    show()

  cat("\n    control: the same against the GC-rich genes (decile 10)\n")
  print(cor.test(per_strain$`GC-rich`, per_strain$median_defense, method = "spearman", exact = FALSE))
}

claim("Fig. 3K", "the correlation of the defense systems with each GC decile",
      "more so than any other GC decile; consistent across the iModulons dataset for E. coli, P. aeruginosa, P. putida, S. elongatus and A. baumannii")
system_sets = sheet(genesets_file, "system_sets", "03-gene-sets/figure-gene-sets.R")
genesets = sheet(genesets_file, "genesets", "03-gene-sets/figure-gene-sets.R")
if (!is.null(system_sets)) {
  decile_names = if (!is.null(genesets)) genesets %>% distinct(set_id, set_name) else tibble(set_id = numeric(), set_name = character())
  system_sets %>% shown_option() %>%
    mutate(set_id = as_number(set_id), corr = as_number(corr)) %>%
    filter(set_id <= -1, set_id >= -10) %>%
    left_join(decile_names %>% mutate(set_id = as_number(set_id)), by = "set_id") %>%
    group_by(adjustment, set_id, set_name) %>%
    summarize(systems = n(), median_r = median(corr, na.rm = TRUE), .groups = "drop") %>%
    arrange(adjustment, set_id) %>% show(n = 40)
  cat("    per genome, the AT-rich decile only:\n")
  system_sets %>% shown_option() %>%
    mutate(set_id = as_number(set_id), corr = as_number(corr)) %>%
    filter(set_id == -1) %>%
    group_by(dataset, genome, adjustment) %>%
    summarize(systems = n(), median_r = median(corr, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(median_r)) %>% show(n = 40)
}

claim("Fig. 3L", "the response of the GC deciles to the hns deletions",
      "the hns deletion lifts the silencing of the most AT-rich decile (log2FC = 1.74, and log2FC = 2.75 in the stpA-hns double mutant) while leaving the most GC-rich decile unchanged")
gc_deciles = sheet(hns_file, "gc_deciles", "06-at-rich-silencing/hns-knockouts/figure-hns.R")
if (!is.null(gc_deciles))
  gc_deciles %>%
    pivot_longer(-c(gc_decile, n_genes, gc_min, gc_median, gc_max), names_to = "contrast", values_to = "log2fc") %>%
    mutate(gc_decile = as_number(gc_decile), log2fc = as_number(log2fc)) %>%
    filter(gc_decile %in% c(1, 10)) %>%
    transmute(contrast, gc_decile, n_genes = as_number(n_genes), log2fc, fold = fold(log2fc)) %>%
    arrange(gc_decile, contrast) %>% show(n = 40)

claim("Fig. 3M", "the response of the defense systems of E. coli K-12 to the hns deletions",
      "four of the seven defense systems were overexpressed in the mutants: Lit (log2FC = 2.61), the type I-E CRISPR-Cas system (log2FC = 4.38) and the type IV R-M systems (log2FC = 1.92 and log2FC = 3.05)")
hns_defense = sheet(hns_file, "defense", "06-at-rich-silencing/hns-knockouts/figure-hns.R")
if (!is.null(hns_defense))
  hns_defense %>%
    mutate(across(c(log2fc, percentile), as_number)) %>%
    group_by(contrast, defense_system, defense_type) %>%
    summarize(genes = n(), median_log2fc = median(log2fc), fold = fold(median(log2fc)),
              median_percentile = median(percentile), .groups = "drop") %>%
    arrange(contrast, desc(median_log2fc)) %>% show(n = 60)

# 3N (hns, stpA) and the leuO panel of the supplementary figure: the log2 FC of each marker in each medium and growth
# phase, relative to LB 37 C. The points of the panel are strains, so the test across strains is a one-sample signed
# rank test of their log2 FC against 0. The percentile of that log2 FC among all genes of the same genome is tested
# against 50 in the same way: it asks whether the marker moves more than the transcriptome around it does, which is the
# claim the panel makes. P values are corrected across all marker x condition x phase tests (Benjamini-Hochberg).
claim("Fig. 3N", "the expression of hns, stpA and leuO across conditions",
      "hns was downregulated while stpA and the H-NS antagonist leuO were upregulated in overnight LB + 10g/L NaCl compared to LB 37 C, with the opposite pattern in LB 20 C")
markers_of_interest = c("hns", "stpA", "leuO")
hns_markers = sheet(vignettes_file, "hns_markers", "06-at-rich-silencing/salt/figure-salt-vignettes.R")
marker_stats = NULL
if (!is.null(hns_markers)) {
  hns_markers = hns_markers %>% mutate(across(c(log2fc, p, percentile), as_number))
  marker_stats = hns_markers %>%
    filter(marker %in% markers_of_interest) %>%
    group_by(marker = factor(marker, levels = markers_of_interest), phase, condition) %>%
    summarize(n_strains = n(), median_log2fc = median(log2fc), share_up = mean(log2fc > 0),
              p_log2fc = wilcox.test(log2fc, mu = 0, exact = FALSE)$p.value,
              median_percentile = median(percentile),
              p_percentile = wilcox.test(percentile, mu = 50, exact = FALSE)$p.value,
              n_strains_p05 = sum(p < 0.05), .groups = "drop") %>%
    mutate(q_log2fc = p.adjust(p_log2fc, method = "BH"), q_percentile = p.adjust(p_percentile, method = "BH")) %>%
    arrange(marker, phase, condition)
  show(marker_stats, n = 60)

  # One row per condition and growth phase, the three markers side by side: median log2 FC across the strains and the
  # significance of that log2 FC against 0 (one-sample signed rank, as above). A marker missing from a strain leaves no
  # row rather than a zero, so the medians are taken over the strains that have it and the counts are printed below.
  cat("\n    median log2 FC and test against 0, per condition and growth phase\n")
  marker_stats %>%
    select(marker, phase, condition, median_log2fc, p_log2fc) %>%
    pivot_wider(names_from = marker, values_from = c(median_log2fc, p_log2fc), names_glue = "{marker}_{.value}") %>%
    select(phase, condition, all_of(as.vector(outer(markers_of_interest, c("median_log2fc", "p_log2fc"), paste, sep = "_")))) %>%
    arrange(phase, condition) %>% show()

  # How many strains carry each marker: hns, stpA and leuO are single genes, absent from a strain when its annotation
  # does not name them or when the gene is not in the expression matrix
  cat("\n    strains per marker (the medians above are taken over these)\n")
  hns_markers %>%
    filter(marker %in% markers_of_interest) %>%
    count(marker = factor(marker, levels = markers_of_interest), phase, condition, name = "n_strains") %>%
    pivot_wider(names_from = marker, values_from = n_strains, names_prefix = "n_") %>%
    arrange(phase, condition) %>% show()
}

# Supplementary text: the per-system model of the coupling to the AT-rich genes. One mixed model over every system of
# every strain, with the slope on the AT-rich response allowed to vary with the system's own GC percentile, so the
# question is whether an AT-rich system follows the AT-rich genes more closely than a GC-rich one does. The table
# holds the fixed effects, and system_rho the correlation of each system to the AT-rich genes.
claim("Suppl. text", "the coupling of each defense system to the AT-rich genes",
      "the supplementary text quotes the slope on the AT-rich response and its interaction with the GC percentile")
at_model_file = paste0(tables_dir, "suppl-text-at-coupling-model.xlsx")
at_model = sheet(at_model_file, "model", "06-at-rich-silencing/salt/figure-salt-vignettes.R")
if (!is.null(at_model))
  at_model %>% mutate(across(c(estimate, std_error, df, t, p), as_number)) %>% show(n = 20)
at_system_rho = sheet(at_model_file, "system_rho", "06-at-rich-silencing/salt/figure-salt-vignettes.R")
if (!is.null(at_system_rho))
  at_system_rho %>%
    mutate(across(c(rho, gc_percentile), as_number)) %>%
    { bind_rows(mutate(., gc_class = "every system"),
                filter(., gc_percentile < 20) %>% mutate(gc_class = "AT-rich systems (GC percentile < 20)"),
                filter(., gc_percentile >= 20) %>% mutate(gc_class = "other systems")) } %>%
    group_by(gc_class) %>%
    summarize(systems = n(), median_rho = median(rho, na.rm = TRUE),
              share_positive = mean(rho > 0, na.rm = TRUE), .groups = "drop") %>% show()

# =============================================================================================================
# Figure 4: genomic context and local regulators
# =============================================================================================================

cat("\n\n==================== Figure 4: local regulation ====================\n")

claim("Fig. 4B", "the co-expression of the defense systems of the same island",
      "their expression was more strongly correlated with each other compared to other defense systems")
island_pairs = sheet(islands_file, "island_pairs", "07-local-regulation/0-prep-islands.R")
cat(sprintf("    the option the panel draws: %s samples, %s, %s\n", display_samples, figure4_method, figure4_adjustment))
if (!is.null(island_pairs))
  island_pairs %>%
    filter(samples == display_samples, method == figure4_method, adjustment == figure4_adjustment) %>%
    mutate(across(c(median_abs_r, median_r, n_pairs), as_number)) %>%
    group_by(context) %>%
    summarize(groups = n(), pairs = sum(n_pairs), median_abs_r = median(median_abs_r), .groups = "drop") %>%
    arrange(desc(median_abs_r)) %>% show()

claim("Suppl. Fig. 12", "the same across the iModulons species",
      "a similar but non-significant pattern, with seven out of nine islands showing stronger internal correlations")
im_island_pairs = sheet(imodulons_correlations_file, "island_pairs", "04-imodulons/0-prep-imodulons.R")
if (!is.null(im_island_pairs)) {
  cat(sprintf("    the option the panel draws: %s samples, %s centring, %s, %s\n",
              display_imodulons_samples, display_centring, figure4_method, imodulons_adjustment))
  shown_islands = im_island_pairs %>% shown_option(method = figure4_method) %>%
    filter(adjustment == imodulons_adjustment) %>% mutate(median_abs_r = as_number(median_abs_r))
  shown_islands %>% group_by(context) %>%
    summarize(rows = n(), median_abs_r = median(median_abs_r), .groups = "drop") %>% show()
  # one island at a time: is its internal co-expression above the systems encoded elsewhere in the same genome?
  shown_islands %>%
    select(reference, island, context, median_abs_r) %>%
    pivot_wider(names_from = context, values_from = median_abs_r) %>% show(n = 20)
}

claim("Fig. 4D", "the candidate local regulators of the Picard-T collection",
      "scanning the neighbourhood (+/-10 kb) of the 32 defense islands and 78 lone systems identified 38 and 61 candidate regulators, respectively")
windows = sheet(islands_file, "windows", "07-local-regulation/0-prep-islands.R")
if (!is.null(windows)) windows %>% count(context, name = "windows_scanned") %>% show()   # the 32 and the 78 of the claim
regulators = sheet(islands_file, "regulators", "07-local-regulation/0-prep-islands.R")
regulator_pairs = NULL
if (!is.null(regulators)) {
  regulator_pairs = regulators %>%
    mutate(across(c(abs_r_system, abs_r_flanking, abs_r_random), as_number),
           across(c(tested, tested_target), as.logical)) %>%
    filter(samples == display_samples, method == figure4_method, adjustment == figure4_adjustment)   # the option drawn
  # A candidate within 10 kb of both an island and a lone system belongs to the island. Counted per context it would
  # appear in both rows, and the two rows would sum above the number of distinct candidates; the pairs are unaffected,
  # since a pair takes the context of its system, which is what the panel's shapes encode
  primary_context = regulator_pairs %>% distinct(reference, regulator, context) %>%
    group_by(reference, regulator) %>%
    summarize(primary = if (any(context == "Island")) "Island" else "Lone system", .groups = "drop")
  regulator_pairs %>%
    left_join(primary_context, by = c("reference", "regulator")) %>%
    group_by(context) %>%
    summarize(candidate_regulators = n_distinct(regulator[context == primary]),
              systems = n_distinct(paste(reference, defense_system)),
              regulator_system_pairs = n(), strains = n_distinct(reference), .groups = "drop") %>% show()
  # the three classes the text groups these candidates into (phage- and prophage-associated, uncharacterised HTH,
  # transcriptional regulators with no annotated domain) are a manual reading of the products, so the products
  # themselves are printed rather than a classification of this script's own
  cat("    the products of the candidates, one row per candidate regulator:\n")
  regulator_pairs %>% distinct(reference, regulator, kind, product) %>%
    count(kind, product, name = "candidates") %>% arrange(desc(candidates)) %>% show(n = 60)
  cat("    candidates whose product names a WYL domain:\n")
  regulator_pairs %>% distinct(reference, regulator, product) %>%
    filter(str_detect(product, "WYL")) %>% show()
}

# 4C: are the candidate regulators co-transcribed with the system they are paired with? A regulator on the same
# transcription unit as its target is not a trans-acting regulator of it: its correlation with the system is what
# co-transcription produces, so the pairs of the panel should be read apart from it. The TU map covers the units that
# carry a defense gene (02-transcriptional-units), so a regulator on no such unit is not on the system's TU.
claim("Fig. 4C,D", "whether the candidate regulators are co-transcribed with their system",
      "the island of NILS44 is consistent with a single island-level transcriptional unit; the candidates of D are read as trans-acting")
same_tu_pairs = NULL
if (!is.null(regulator_pairs) && !is.null(tu_genes_all)) {
  tu_genes = tu_genes_all %>% select(reference, Geneid, tu_id, tu_systems, relative_to_defense_genes)
  same_tu_pairs = regulator_pairs %>%
    left_join(tu_genes %>% rename(regulator = Geneid, regulator_tu = tu_id), by = c("reference", "regulator")) %>%
    mutate(on_defense_tu = !is.na(regulator_tu),
           same_tu = on_defense_tu & map2_lgl(tu_systems, defense_system, ~ .y %in% str_split(.x, ",")[[1]]))

  same_tu_pairs %>%
    summarize(pairs = n(), n_same_tu = sum(same_tu), share_same_tu = mean(same_tu),
              regulators = n_distinct(regulator), regulators_same_tu = n_distinct(regulator[same_tu]),
              on_no_defense_tu = sum(!on_defense_tu)) %>% show()

  # One row per candidate regulator rather than per pair: a regulator of an island is paired with each system of that
  # island, so it counts as co-transcribed when it shares a TU with at least one of them (sharing a TU with all of them
  # is not expected: the systems of an island are rarely on one unit). on_any_defense_tu is wider: the regulator lies on
  # a unit carrying a defense gene, not necessarily one of the systems it is paired with.
  regulator_table = function(d){
    d %>%
      group_by(context, regulator) %>%
      summarize(on_target_tu = any(same_tu), on_any_defense_tu = any(on_defense_tu), systems = n(),
                median_abs_r = median(abs_r_system, na.rm = TRUE), .groups = "drop") %>%
      group_by(context) %>%
      summarize(regulators = n(), n_on_target_tu = sum(on_target_tu), share_on_target_tu = round(mean(on_target_tu), 3),
                n_on_any_defense_tu = sum(on_any_defense_tu), median_systems_per_regulator = median(systems),
                median_abs_r_on_target_tu = median(median_abs_r[on_target_tu], na.rm = TRUE),
                median_abs_r_other = median(median_abs_r[!on_target_tu], na.rm = TRUE), .groups = "drop")
  }

  cat("\n    at the level of candidate regulators, per context\n")
  regulator_table(same_tu_pairs) %>% show(n = 10)

  # The upper right quadrant of the panel: the pairs whose correlation with the system beats both controls. The panel
  # draws one point per regulator x system pair and drops the pairs without a flanking control, so the quadrant is taken
  # at pair level, exactly as drawn, and a regulator counts here when at least one of its pairs falls in it.
  quadrant_pairs = same_tu_pairs %>%
    mutate(margin_flanking = abs_r_system - abs_r_flanking, margin_random = abs_r_system - abs_r_random) %>%
    filter(!is.na(margin_flanking), margin_flanking > 0, margin_random > 0)

  cat(sprintf("\n    the upper right quadrant of 4D (%d of %d pairs: |%s| with the system above both controls)\n",
              nrow(quadrant_pairs), sum(!is.na(same_tu_pairs$abs_r_flanking)),
              c("pearson" = "r", "spearman" = "rho")[[figure4_method]]))
  regulator_table(quadrant_pairs) %>% show(n = 10)

  cat("\n    where the regulator sits on the TU of its system (same_tu pairs only)\n")
  same_tu_pairs %>% filter(same_tu) %>% count(relative_to_defense_genes, name = "pairs") %>% show()

  cat("\n    the pairs taken to the reporter assay: none of them should be on the system's TU\n")
  same_tu_pairs %>% filter(tested_target) %>%
    select(reference, tested_TF, defense_system, same_tu, abs_r_system) %>%
    arrange(desc(same_tu), reference) %>% show()
}

claim("Fig. 4E-G", "the reporter assays of the candidate regulators",
      "14 regulator:promoter pairs built from nine candidate regulators, eight defense promoters, three islands and two lone systems across five strains; nine of the fourteen show a significant effect, five activating and four repressing, by 1.4- to 2.6-fold in stationary phase (q < 0.05)")
effects = sheet(tf_reporter_file, "effects", "07-local-regulation/0-prep-TF-data.R")
constructs = sheet(tf_reporter_file, "constructs", "07-local-regulation/0-prep-TF-data.R")
if (!is.null(effects)) {
  effects %>%
    transmute(island, promoter, TF, pcw, effect = as_number(effect), fold = fold(as_number(effect)),
              q_BH = as_number(q_BH), outcome, cis_trans, prediction) %>%
    arrange(q_BH) %>% show(n = 30)
  effects %>%
    # a regulator is a gene in a strain, not a name: two strains can carry a TF of the same name, which counted as one
    mutate(effect = as_number(effect), q_BH = as_number(q_BH), significant = q_BH < 0.05,
           regulator_id = if ("TF_locus_tag" %in% names(.)) TF_locus_tag else paste(island, TF)) %>%
    summarize(pairs = n(), regulators = n_distinct(regulator_id), promoters = n_distinct(paste(island, promoter)),
              strains = n_distinct(island), n_significant = sum(significant),
              activating = sum(significant & effect > 0), repressing = sum(significant & effect < 0),
              smallest_fold = fold(min(abs(effect[significant]))),
              largest_fold = fold(max(abs(effect[significant])))) %>% show()
  # one line per regulator, so the count above can be read off rather than taken on trust
  cat("    the regulators, one line each:\n")
  effects %>%
    mutate(regulator_id = if ("TF_locus_tag" %in% names(.)) TF_locus_tag else paste(island, TF)) %>%
    count(island, TF, regulator_id, name = "promoters_tested") %>% show(n = 20)
}
if (!is.null(constructs))
  constructs %>%
    count(cis_trans, name = "constructs") %>% show()

claim("Fig. 4H", "the reporter effects against the co-expression measured by RNA-seq",
      "the co-expression captures both the sign and the size of the effects for the ten regulator:promoter pairs acting in trans (rho = 0.81, p = 0.008)")
trans_effects = sheet(tf_reporter_file, "effects", "07-local-regulation/0-prep-TF-data.R")
if (!is.null(trans_effects)) {
  trans = trans_effects %>%
    mutate(effect = as_number(effect), coexpression_r = as_number(coexpression_r)) %>%
    filter(cis_trans == "trans", !is.na(coexpression_r), !is.na(effect))
  cat(sprintf("    %d pairs acting in trans with a co-expression value\n", nrow(trans)))
  # coexpression_r is the AT-adjusted correlation the panel plots, and the test is the exact one it reports: over ten
  # pairs the normal approximation gives a visibly different p for the same rho (0.005 against 0.008)
  if (nrow(trans) > 2) print(suppressWarnings(cor.test(trans$coexpression_r, trans$effect, method = "spearman")))
}

claim("Suppl. Fig. 13", "the expression of the candidate regulators across the Picard-T dataset",
      "in BW25113, AlpA is upregulated in LB + 10g/L NaCl (log2FC = 3.2)")
tf_expression = sheet(tf_reporter_file, "tf_expression", "07-local-regulation/0-prep-TF-data.R")
if (!is.null(tf_expression))
  tf_expression %>%
    transmute(island, TF, comparison, medium, log2_FC = as_number(log2_FC), padj = as_number(padj)) %>%
    arrange(desc(abs(log2_FC))) %>% show(n = 40)

claim("Fig. 4G, bottom", "the defense promoters without their regulator",
      "13 of 16 promoter:medium combinations differ from LB, with minimal medium lowering activity by up to five fold (log2FC = -2.4) and salt raising the activity of four promoters")
baseline = sheet(tf_reporter_file, "baseline", "07-local-regulation/0-prep-TF-data.R")
if (!is.null(baseline)) {
  baseline %>%
    transmute(island, promoter, medium, log2_FC = as_number(log2_FC), fold = fold(as_number(log2_FC)),
              n = as_number(n), q_BH = as_number(q_BH), significance) %>%
    arrange(medium, log2_FC) %>% show(n = 40)
  baseline %>%
    mutate(log2_FC = as_number(log2_FC), q_BH = as_number(q_BH), significant = q_BH < 0.05) %>%
    summarize(combinations = n(), promoters = n_distinct(paste(island, promoter)), media = n_distinct(medium),
              n_significant = sum(significant), lowest_log2_FC = min(log2_FC), lowest_fold = fold(min(log2_FC)),
              highest_log2_FC = max(log2_FC)) %>% show()
  baseline %>%
    mutate(log2_FC = as_number(log2_FC), q_BH = as_number(q_BH)) %>%
    group_by(medium) %>%
    summarize(promoters = n(), significant = sum(q_BH < 0.05), significantly_up = sum(q_BH < 0.05 & log2_FC > 0),
              significantly_down = sum(q_BH < 0.05 & log2_FC < 0), lowest_log2_FC = min(log2_FC), .groups = "drop") %>% show()
}

claim("Fig. 4I", "the regulation of the defense systems of the iModulons database",
      "known regulators for 19 defense systems across six of 11 species, 29 systems assigned to at least a global or local iModulon, 80 candidate local regulators across 55 systems; 20% of the systems have a global regulator and 17% belong to a large iModulon; local evidence comes mostly from the candidates (65%) rather than from annotated regulators (7%)")
known_regulators = sheet(imodulons_correlations_file, "known_regulators", "04-imodulons/0-prep-imodulons.R")
system_imodulons = sheet(imodulons_correlations_file, "system_imodulons", "04-imodulons/0-prep-imodulons.R")
candidate_systems = sheet(imodulons_correlations_file, "candidate_systems", "04-imodulons/0-prep-imodulons.R")
# A system counts as regulated when the entry is global or local (Methods): a specific regulator or iModulon is a
# regulon too small to be global that does not sit at the system's locus, and the panel's two axes leave it out. The
# headline counts follow that rule, and the class breakdown under each keeps all three so the specific rows stay visible
regulated = function(x) x %>% filter(class %in% c("global", "local"))
if (!is.null(known_regulators)) {
  cat("    as the text counts them: known regulators that are global or local\n")
  known_regulators %>% regulated() %>%
    summarize(systems_with_a_known_regulator = n_distinct(paste(reference, defense_system)),
              species = n_distinct(reference), regulator_system_pairs = n()) %>% show()
  known_regulators %>% count(class, name = "regulator_system_pairs") %>% show()
}
if (!is.null(system_imodulons)) {
  cat("    as the text counts them: iModulons that are global or local\n")
  system_imodulons %>% regulated() %>%
    summarize(systems_in_an_imodulon = n_distinct(paste(reference, defense_system)),
              species = n_distinct(reference), system_imodulon_pairs = n()) %>% show()
  system_imodulons %>% count(class, name = "system_imodulon_pairs") %>% show()
}
if (!is.null(candidate_systems))
  candidate_systems %>%
    summarize(candidate_regulators = n_distinct(paste(reference, regulator)),
              systems_with_a_candidate = n_distinct(paste(reference, defense_system)),
              species = n_distinct(reference)) %>% show()
per_species = sheet(imodulons_summary_file, "per_species", "04-imodulons/figure-imodulons-global-local.R")
if (!is.null(per_species)) {
  per_species %>% mutate(systems = as_number(systems)) %>%
    group_by(category) %>% summarize(systems = sum(systems), .groups = "drop") %>%
    mutate(share = systems / sum(systems)) %>% arrange(desc(systems)) %>% show()
  show(per_species %>% mutate(systems = as_number(systems)), n = 60)
}
sankey = sheet(imodulons_summary_file, "sankey", "04-imodulons/figure-imodulons-global-local.R")
if (!is.null(sankey)) {
  sankey = sankey %>% mutate(systems = as_number(systems))
  show(sankey, n = 40)
  cat("    the strata of each axis as shares of all systems:\n")
  bind_rows(sankey %>% group_by(axis = "local", stratum = local) %>% summarize(systems = sum(systems), .groups = "drop"),
            sankey %>% group_by(axis = "global", stratum = global) %>% summarize(systems = sum(systems), .groups = "drop")) %>%
    group_by(axis) %>% mutate(share = systems / sum(systems)) %>% ungroup() %>% show(n = 20)
}

# =============================================================================================================
# Figure 5: the functional relevance of the variation
# =============================================================================================================

cat("\n\n==================== Figure 5: CRISPR-Cas ====================\n")

claim("Fig. 5A", "the expression of the type I-E CRISPR-Cas systems across the Picard-T strains",
      "expression highly variable across strains; most express the system at very low levels, ECOR-44 and even more so ECOR-46 express theirs at higher levels")
crispr_rank = sheet(figure5_file, "rank", "08-figures/figure-5/figure-5ab-crispr-expression.R",
                    needs = c("reference", "Geneid", "condition", "top_percent"))
if (!is.null(crispr_rank))
  crispr_rank %>%
    mutate(top_percent = as_number(top_percent)) %>%
    group_by(reference) %>%
    summarize(cas_genes = n_distinct(Geneid), conditions = n_distinct(condition),
              median_top_percent = median(top_percent), .groups = "drop") %>%
    arrange(median_top_percent) %>% show(n = 20)

claim("Fig. 5B", "the gain from switching strain and condition",
      "an increase of almost ten fold, up to CLR = 0.78")
crispr_expression = sheet(figure5_file, "expression", "08-figures/figure-5/figure-5ab-crispr-expression.R")
if (!is.null(crispr_expression)) {
  # the panel is one point per run and gene, each strain in the medium its interference assay is run in; the gain is
  # the difference of the two medians on the CLR (log2) scale, so the fold change is 2 to that difference
  by_strain = crispr_expression %>% mutate(clr = as_number(clr)) %>%
    group_by(label) %>%
    summarize(runs = n_distinct(sample), genes = n_distinct(gene), median_clr = median(clr),
              max_gene_median_clr = max(tapply(clr, gene, median)), .groups = "drop") %>%
    arrange(median_clr)
  show(by_strain)
  if (nrow(by_strain) == 2)
    cat(sprintf("    computed:     %.2f to %.2f CLR, a %.1f fold increase; the highest gene median is %.2f\n",
                by_strain$median_clr[1], by_strain$median_clr[2],
                2^(by_strain$median_clr[2] - by_strain$median_clr[1]), max(by_strain$max_gene_median_clr)))
}

claim("Suppl. Fig. 14", "the expression of the ECOR-46 locus across the conditions",
      "the CRISPR-Cas system in ECOR-46 was more expressed in LB 20 C than in the other conditions")
crispr_conditions = sheet(figure5_file, "conditions", "08-figures/figure-5/figure-5ab-crispr-expression.R")
if (!is.null(crispr_conditions))
  crispr_conditions %>% mutate(clr = as_number(clr)) %>%
    group_by(reference, medium, phase) %>%
    summarize(runs = n_distinct(sample), genes = n_distinct(gene), median_clr = median(clr), .groups = "drop") %>%
    arrange(desc(median_clr)) %>% show(n = 30)

claim("Fig. 5C, Suppl. Table 2", "the CRISPR interference measured by transformation",
      "the system of ECOR-46 in optimised conditions showed the highest interference (5-fold reduction in transformation rate), significantly more than the same strain at 37 C and than BW25113 at either temperature (2 to 3 fold reduction)")
crispr_estimates = sheet(crispr_file, "estimates", "08-figures/figure-5/figure-5c-crispr-interference.R")
if (!is.null(crispr_estimates)) show(crispr_estimates, n = 20)
crispr_contrasts = sheet(crispr_file, "contrasts", "08-figures/figure-5/figure-5c-crispr-interference.R")
if (!is.null(crispr_contrasts)) show(crispr_contrasts, n = 20)

claim("Suppl. Fig. 16", "the same defense systems across genetic backgrounds, cited from the last sentence of the section",
      "no published value: the figure moved to the supplement in the revision, and its legend carries the result")
homolog_pairs = sheet(homologs_file, "homolog_pairs", "07-local-regulation/0-prep-homologs.R")
if (!is.null(homolog_pairs)) {
  cat(sprintf("    the option the panel draws: %s, %s\n", figure4_method, figure4_adjustment))
  shown_homologs = homolog_pairs %>% shown_option(method = figure4_method) %>%
    filter(adjustment == figure4_adjustment) %>% mutate(corr = as_number(corr))
  shown_homologs %>% group_by(relationship) %>%
    summarize(pairs = n(), systems = n_distinct(c(defense_system_1, defense_system_2)),
              median_r = median(corr, na.rm = TRUE),
              share_positive = mean(corr > 0, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(median_r)) %>% show()
  # the panel's test: pairs are not independent, a system enters many of them (figure-homologs.R)
  if (n_distinct(shown_homologs$relationship) > 1)
    pairwise.wilcox.test(shown_homologs$corr, shown_homologs$relationship, p.adjust.method = "BH") %>% print()
}

# =============================================================================================================
# What could not be computed
# =============================================================================================================

cat("\n\n==================== tables that were missing ====================\n")
if (length(missing) == 0) {
  cat("None: every claim above was computed from a table of this pipeline.\n")
} else {
  cat("Each line is a table a claim needed, and the script that writes it. Run those, then this report again.\n")
  cat(paste0("  ", sort(missing), collapse = "\n"), "\n")
}
