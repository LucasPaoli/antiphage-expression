# The goal of this script is to test whether the AT-rich genes that co-vary with defense systems reflect H-NS silencing
# rather than a technical GC bias, using the H-NS knockouts of the E. coli K-12 compendium (iModulons K-12 modulome,
# used in the paper): MG1655 delta-hns vs wild type in LB (project "hns", PRJEB14391, with and without spike-in), and
# delta-stpA delta-hns vs wild type in M9 (project "nap_ko"), with the delta-fis, delta-hfq and delta-ihfA delta-infB
# knockouts of the same project as controls (other nucleoid-associated proteins or global regulators that do not
# silence AT-rich DNA).
#
# GC content of the K-12 genes comes from 03-compute-GC.py (sequence analysis kept in Python).
#
# Log2 fold changes are differences of the iModulonDB X values between samples of the same project: X is
# log2(TPM + 1) centred on a reference condition within each project, so differences within a project are those of
# log2(TPM + 1). H-NS binds and silences AT-rich, horizontally acquired DNA (Navarre et al. 2006, Science 313:236;
# Lucchini et al. 2006, PLoS Pathog 2:e81) and represses the K-12 cas operon (Pul et al. 2010, Mol Microbiol 75:1495).
#
# Questions:
#   1. do the AT-rich genes go up in the H-NS knockouts, and not in the control knockouts (GC decile log2 FC)?
#   2. are the K-12 defense systems derepressed (log2 FC of each system, percentile among the non-defense genes)?
#      (2b, 2c: are the defense systems AT-rich, and do they co-vary with the AT-rich genes as genes of the same GC content?)
#   3. are the genes that co-vary with a defense system (PRECISE-1K samples, independent of the knockouts; Picard-T
#      across conditions, raw, from 01-picardt-correlations.R) the genes derepressed by the loss of H-NS
#      (Spearman rho between r(system, gene) and the gene's log2 FC), also within AT-rich genes and against the
#      control knockouts?
#
# Output: 06-at-rich-silencing/hns-knockouts/main-03ilm-hns-knockouts.xlsx, one sheet per table, read by figure-hns.R
#   contrasts   : knockout contrasts (samples used)
#   gc_deciles  : GC content range (min, median, max) and median log2 FC per GC decile (non-defense genes), one column
#                 per contrast
#   defense     : log2 FC of each K-12 defense gene and system, with its percentile among the non-defense genes
#   covariation : per defense system and contrast, Spearman rho between r(system, gene) and the gene's log2 FC
#   gc_genes    : GC content of every gene, defense or not (E. coli K-12, and the 15 Picard-T strains)
#   gc_systems  : median GC content of each defense system, with its percentile among the non-defense genes of its genome
#   at_coupling : Picard-T, raw, r of each defense system with the AT-rich profile across conditions, with its GC content
#                 and its percentile among all non-defense genes and among the genes of the same GC decile
#   at_coupling_trend : r of the non-defense genes with the AT-rich profile, median and IQR per GC content bin (40 bins,
#                 Picard-T strains pooled)
#   gene_fc     : log2 FC of every K-12 gene in each contrast, with its name, GC content and decile (read by
#                 06-at-rich-silencing/salt/0-prep-salt-vignettes.R: H-NS signature and genome-wide comparison with salt)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

imodulons_dir = paste0(data_root, "transcriptomics/imodulons/")
x_table = paste0(imodulons_dir, "IMODULONS-SUMMARY-LOGTPM.tsv.gz")                                       # iModulonDB X matrices used in the paper

# Picard-T

hns_file = paste0(tables_dir, "main-03ilm-hns-knockouts.xlsx")   # output: one sheet per table

# K-12 modulome samples (metadata_qc_with_p1k.csv of SBRG/precise1k, commit 4829b83): knockout vs wild type of the same project
contrasts = tribble(
  ~contrast,                         ~project, ~knockout_samples,       ~wild_type_samples,
  "delta-hns",                       "hns",    "ERX1521040,ERX1521041", "ERX1521044,ERX1521045",
  "delta-hns (spike-in)",            "hns",    "ERX1521038,ERX1521039", "ERX1521044,ERX1521045",
  "delta-stpA delta-hns",            "nap_ko", "SRX9847196,SRX9847197", "SRX9847190,SRX9847191",
  "delta-fis (control)",             "nap_ko", "SRX9847192,SRX9847193", "SRX9847190,SRX9847191",
  "delta-hfq (control)",             "nap_ko", "SRX9847194,SRX9847195", "SRX9847190,SRX9847191",
  "delta-ihfA delta-infB (control)", "nap_ko", "SRX9847198,SRX9847199", "SRX9847190,SRX9847191"
)
at_deciles = c(1, 2)   # AT-rich genes for the within-AT test

bakta_gene_names = function(gff_path){
  # Locus tag and gene name of the CDS of a Bakta GFF3 (no name: NA)
  lines = readLines(gff_path, warn = FALSE)
  fasta = which(str_starts(lines, "##FASTA"))
  if (length(fasta) > 0) lines = lines[seq_len(fasta[1] - 1)]
  tibble(line = lines) %>%
    filter(!str_starts(line, "#"), line != "") %>%
    separate(line, into = c("contig", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"),
             sep = "\t", fill = "right") %>%
    filter(feature == "CDS") %>%
    transmute(Geneid = str_match(attributes, "locus_tag=([^;]+)")[, 2],
              gene_name = str_match(attributes, "gene=([^;]+)")[, 2])
}

system_gene_corr = function(mat, systems){
  # Pearson r of each defense system (median of its genes, per sample) with every gene of the matrix
  imap_dfr(systems, function(members, s){
    profile = apply(mat[, members, drop = FALSE], 1, median)
    tibble(defense_system = s, Geneid = colnames(mat), r = as.numeric(cor(profile, mat)))
  })
}

covariation_rows = function(corr, gene_fc){
  # Spearman rho between r(system, gene) and the gene's log2 FC, for all genes, AT-rich genes and the other genes
  corr %>%
    inner_join(gene_fc %>% select(Geneid, gc_decile, all_of(contrasts$contrast)), by = "Geneid") %>%
    pivot_longer(all_of(contrasts$contrast), names_to = "contrast", values_to = "log2fc") %>%
    { bind_rows(mutate(., genes = "all genes"),
                filter(., gc_decile %in% at_deciles) %>% mutate(genes = "AT-rich genes"),
                filter(., !gc_decile %in% at_deciles) %>% mutate(genes = "other genes")) } %>%
    group_by(defense_system, contrast, genes) %>%
    summarize(n_genes = n(), rho = cor(r, log2fc, method = "spearman"), .groups = "drop")
}

# Load input data -----

samples = unique(unlist(str_split(c(contrasts$knockout_samples, contrasts$wild_type_samples), ",")))
x = read_tsv(x_table, col_select = c(reference, Geneim, run_accession, expr), show_col_types = FALSE) %>%
  filter(reference == "ecoli", run_accession %in% samples)
assertthat::assert_that(all(samples %in% x$run_accession), msg = "Well, some knockout samples are not in the X table")

gene_gc = read_tsv(gene_gc_table, show_col_types = FALSE)
defense = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
  filter(reference == "ecoli") %>%
  distinct(Geneid = imodulons_gene_Id, defense_system, defense_type)

precise = read_tsv(imodulons_transcripto_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE) %>%
  filter(reference == "ecoli")
condition_clr = read_tsv(condition_clr_table, show_col_types = FALSE) %>% filter(in_correlations)
picard_defense = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c")

# Knockout log2 fold changes -----

fc = contrasts %>%
  select(contrast, knockout_samples, wild_type_samples) %>%
  pmap_dfr(function(contrast, knockout_samples, wild_type_samples){
    ko = str_split(knockout_samples, ",")[[1]]
    wt = str_split(wild_type_samples, ",")[[1]]
    x %>% group_by(Geneid = Geneim) %>%
      summarize(log2fc = mean(expr[run_accession %in% ko]) - mean(expr[run_accession %in% wt]), .groups = "drop") %>%
      mutate(contrast = contrast)
  }) %>%
  pivot_wider(names_from = contrast, values_from = log2fc)

# Genes: name, GC content, GC decile, defense
fc = fc %>%
  inner_join(gene_gc %>% filter(dataset == "iModulons", genome == "ecoli") %>% select(Geneid, gene_name, gc), by = "Geneid") %>%
  left_join(defense, by = "Geneid") %>%
  mutate(gc_decile = gc_decile(gc, gc[is.na(defense_system)]))   # 00-utilities: decile among the non-defense genes (1 = AT-rich)

# 1. AT-rich genes -----

gc_deciles = fc %>%
  filter(is.na(defense_system)) %>%
  group_by(gc_decile) %>%
  summarize(n_genes = n(), gc_min = min(gc), gc_median = median(gc), gc_max = max(gc), across(all_of(contrasts$contrast), median))
gc_deciles %>% print()

# 2. Defense genes and systems, percentile of the log2 FC among the non-defense genes -----

background = fc %>% filter(is.na(defense_system))
defense_fc = bind_rows(
  fc %>% filter(!is.na(defense_system)) %>%
    select(defense_system, defense_type, Geneid, gene_name, gc, all_of(contrasts$contrast)),
  fc %>% filter(!is.na(defense_system)) %>%
    group_by(defense_system, defense_type) %>%
    summarize(Geneid = "system", gene_name = "median", gc = median(gc), across(all_of(contrasts$contrast), median),
              .groups = "drop")) %>%
  pivot_longer(all_of(contrasts$contrast), names_to = "contrast", values_to = "log2fc") %>%
  mutate(percentile = map2_dbl(contrast, log2fc, ~ percentile_of(.y, background[[.x]]))) %>%
  arrange(defense_system, Geneid, contrast)
defense_fc %>% filter(Geneid == "system") %>% select(defense_system, contrast, log2fc, percentile) %>% print(n = 50)

# 2b. GC content of the defense systems vs all genes -----

# K-12 (the knockouts' genome) and the Picard-T strains; a system is the median GC of its genes, ranked among the
# non-defense genes of its genome (percentile; 50 = like any gene)
gc_genes = bind_rows(
  gene_gc %>% filter(dataset == "iModulons", genome == "ecoli") %>%
    left_join(defense %>% distinct(Geneid, defense_system), by = "Geneid") %>%
    transmute(dataset = "E. coli K-12", genome, Geneid, gc, defense_system),
  gene_gc %>% filter(dataset == "Picard-T") %>%
    left_join(picard_defense %>% distinct(genome = reference, Geneid, defense_system), by = c("genome", "Geneid")) %>%
    transmute(dataset = "Picard-T", genome, Geneid, gc, defense_system)) %>%
  filter(!is.na(gc))

gc_systems = gc_genes %>%
  filter(!is.na(defense_system)) %>%
  group_by(dataset, genome, defense_system) %>%
  summarize(n_genes = n(), gc = median(gc), .groups = "drop") %>%
  mutate(percentile = pmap_dbl(list(dataset, genome, gc), function(d, g, x)
    percentile_of(x, gc_genes$gc[gc_genes$dataset == d & gc_genes$genome == g & is.na(gc_genes$defense_system)])))

gc_systems %>%
  group_by(dataset) %>%
  summarize(n_systems = n(), median_gc = median(gc), median_percentile = median(percentile),
            below_20 = mean(percentile < 20), wilcox_p = wilcox.test(percentile, mu = 50, exact = FALSE)$p.value)

# 2c. Coupling with the AT-rich genes vs GC content -----

# Picard-T, across conditions (replicate runs averaged), raw: correlation of each defense system (median CLR of its
# genes) and of each non-defense gene with the AT-rich profile (median CLR of the non-defense genes of GC decile 1, as
# set -1 of 03-gene-sets). Do systems follow the genes of the same GC content (the trend of the genes), or
# do they sit above it? Systems: percentile among the genes of the same GC decile (50 = like the genes of their GC
# content). Decile 1 genes are part of the profile they are compared with (median of several hundred genes, so a small
# inflation of their r, which makes the comparison conservative for the AT-rich systems).
at_coupling = list(); at_coupling_genes = list()
for (s in sort(unique(condition_clr$reference))){
  at_mat = clr_matrix(condition_clr %>% filter(reference == s) %>% transmute(sample = condition, Geneid, clr))   # 00-utilities
  strain_genes = gc_genes %>% filter(dataset == "Picard-T", genome == s, Geneid %in% colnames(at_mat))
  if (sum(is.na(strain_genes$defense_system)) < n_gc_bins) next   # no GC content for this strain
  bg = strain_genes %>% filter(is.na(defense_system)) %>% mutate(gc_decile = gc_decile(gc, gc))
  at_profile = profiles(at_mat, list(at = bg$Geneid[bg$gc_decile == at_profile_decile]))[, 1]
  bg = bg %>% mutate(corr = as.numeric(cor(at_profile, at_mat[, Geneid, drop = FALSE])))
  strain_systems = strain_genes %>% filter(!is.na(defense_system)) %>% split(.$defense_system) %>% map(~ .x$Geneid)
  if (length(strain_systems) == 0) next
  at_coupling[[s]] = gc_systems %>%
    filter(dataset == "Picard-T", genome == s) %>%
    inner_join(tibble(defense_system = names(strain_systems), corr = as.numeric(cor(at_profile, profiles(at_mat, strain_systems)))), by = "defense_system") %>%
    mutate(gc_decile = gc_decile(gc, bg$gc),
           abs_percentile = percentile_of(corr, bg$corr),
           gc_matched_percentile = map2_dbl(corr, gc_decile, ~ percentile_of(.x, bg$corr[bg$gc_decile == .y])))
  at_coupling_genes[[s]] = bg %>% select(genome, Geneid, gc, gc_decile, corr)
}
at_coupling = bind_rows(at_coupling)
at_coupling_genes = bind_rows(at_coupling_genes)

# Trend of the genes (all strains pooled): median and interquartile range of r in 40 bins of GC content (same number of genes)
at_coupling_trend = at_coupling_genes %>%
  mutate(bin = ntile(gc, 40)) %>%
  group_by(bin) %>%
  summarize(n_genes = n(), gc = median(gc), median_r = median(corr), q25_r = quantile(corr, 0.25), q75_r = quantile(corr, 0.75), .groups = "drop")

# Systems follow the GC trend of the genes (Spearman, systems and genes), and their position relative to the genes of the
# same GC decile (Wilcoxon vs 50)
tibble(units = c("defense systems", "non-defense genes"),
       n = c(nrow(at_coupling), nrow(at_coupling_genes)),
       spearman_gc_r = c(cor(at_coupling$gc, at_coupling$corr, method = "spearman"), cor(at_coupling_genes$gc, at_coupling_genes$corr, method = "spearman")),
       median_r = c(median(at_coupling$corr), median(at_coupling_genes$corr)))
at_coupling %>%
  summarize(n_systems = n(), median_gc_matched_percentile = median(gc_matched_percentile),
            wilcox_p = wilcox.test(gc_matched_percentile, mu = 50, exact = FALSE)$p.value)

# 3. Co-variation with defense systems vs derepression -----

# PRECISE-1K (the knockout samples are not part of it)
mat = precise %>% pivot_wider(id_cols = run_accession, names_from = Geneid, values_from = clr) %>%
  select(-run_accession) %>% as.matrix()
mat = mat[, !apply(is.na(mat), 2, any) & apply(mat, 2, sd) > 0]
systems = defense %>% filter(Geneid %in% colnames(mat)) %>% split(.$defense_system) %>% map(~ .x$Geneid)
covariation = system_gene_corr(mat, systems) %>%
  covariation_rows(background) %>%
  mutate(dataset = "iModulons", genome = "ecoli")

# Picard-T, across conditions (raw), K-12 log2 FC transferred by gene name (names unique in the strain and in
# K-12), defense genes of the strain left out
k12_fc = background %>% filter(!is.na(gene_name)) %>% add_count(gene_name) %>% filter(n == 1) %>%
  select(gene_name, gc_decile, all_of(contrasts$contrast))

for (s in sort(unique(condition_clr$reference))){
  strain_defense = picard_defense %>% filter(reference == s)
  gene_fc = bakta_gene_names(paste0(genome_dir, s, "/", s, "-bakta/", s, ".gff3")) %>%
    filter(!is.na(gene_name)) %>% add_count(gene_name) %>% filter(n == 1) %>% select(-n) %>%
    inner_join(k12_fc, by = "gene_name") %>%
    filter(!Geneid %in% strain_defense$Geneid)
  mat = condition_clr %>% filter(reference == s) %>%
    pivot_wider(id_cols = condition, names_from = Geneid, values_from = clr) %>%
    select(-condition) %>% as.matrix()
  systems = strain_defense %>% filter(Geneid %in% colnames(mat)) %>% split(.$defense_system) %>% map(~ .x$Geneid)
  covariation = bind_rows(covariation, system_gene_corr(mat, systems) %>%
                            covariation_rows(gene_fc) %>%
                            mutate(dataset = "Picard-T", genome = s))
  message(sprintf("  Picard-T %s: %d defense systems, %d genes with a K-12 log2 FC", s, length(systems), nrow(gene_fc)))
}

covariation = covariation %>%
  left_join(bind_rows(defense, picard_defense) %>% distinct(defense_system, .keep_all = TRUE) %>%
              select(defense_system, defense_type), by = "defense_system") %>%
  select(dataset, genome, defense_system, contrast, genes, n_genes, rho, defense_type)

covariation %>%
  group_by(dataset, genes, contrast) %>%
  summarize(n_systems = n(), median_rho = median(rho), share_positive = mean(rho > 0), .groups = "drop") %>%
  arrange(dataset, genes, factor(contrast, levels = contrasts$contrast)) %>%
  print(n = 40)

# Write the tables -----

tables = list(contrasts = contrasts,
              gc_deciles = gc_deciles,
              defense = defense_fc,
              covariation = covariation,
              gc_genes = gc_genes,
              gc_systems = gc_systems,
              at_coupling = at_coupling,
              at_coupling_trend = at_coupling_trend,
              gene_fc = fc %>% select(Geneid, gene_name, gc, gc_decile, defense_system, all_of(contrasts$contrast)))

dir.create(dirname(hns_file), showWarnings = FALSE)
write_result_tables(tables, hns_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table

message(sprintf("written %d sheets to %s", length(tables), hns_file))
