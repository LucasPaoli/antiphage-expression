# The goal of this script is to test whether defense system expression follows alternative sigma factors, using specific
# gene markers (Reviewer 1, 2c: "examine the correlation with alternative sigma-factors by using specific gene markers"),
# as a supplementary figure. Storyline (00-utilities/utilities.R, coupling_tests):
#   - signal: Picard-T across conditions (replicate runs averaged), raw correlations
#   - explanation: the same after removing AT richness (no growth phase adjustment: RpoS is the stationary-phase sigma
#     factor, so its coupling includes the Expo / ON switch)
#   - controls: E. coli K-12 compendium (PRECISE-1K, more samples), and the sigma factor iModulons of the other species
#
# E. coli markers of an alternative sigma factor are the genes whose annotated promoters all use it (RegulonDB 13.5):
# sigma38 (RpoS), sigma32 (RpoH, heat shock), sigma24 (RpoE, envelope stress), sigma54 (RpoN), sigma28 (FliA, flagella)
# and sigma19 (FecI); the sigma factor's activity is the median CLR of its markers (Picard-T: by gene name, names unique
# in the strain; K-12: by b-number). Other species: the sigma factor iModulons (median CLR of their non-defense members),
# named in the compendium's iModulon table (set ids from 03-gene-sets/GENE-SETS.xlsx).
#
# Output: 05-marker-vignettes/sigma-factors/suppl-10-sigma-factors.xlsx, one sheet per table, read by figure-sigma-factors.R
#   markers         : E. coli marker genes per sigma factor (RegulonDB), and in how many genomes they are found
#   sigma_markers   : the marker genes used per genome and sigma factor (also read by 05-marker-vignettes/proxies/0-prep-proxies.R)
#   sigma_activity  : E. coli, defense system x sigma factor activity, per adjustment: r and percentiles (abs, signed,
#                     GC-matched)
#   sigma_imodulons : sigma factor iModulons of the other species (set_id of GENE-SETS.xlsx)
#   imodulon_corr   : other species, defense system x sigma factor iModulon, per adjustment: r and percentiles
#   sigma_control   : r of non-defense genes with each marker, subsampled for display (tests use all genes)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

regulondb_tus = regulondb_table   # RegulonDB 13.5 (TUs, promoters, sigma factors), resolved in 00-utilities: the
                                  # deposit holds it under external/, this machine under transcriptomics/
genesets_file = paste0(tables_dir, "GENE-SETS.xlsx")      # 0-prep-gene-sets.R, sheet genesets
sigma_file = paste0(tables_dir, "suppl-10-sigma-factors.xlsx")    # output: one sheet per table

sigma_names = c("sigma38" = "RpoS", "sigma32" = "RpoH", "sigma24" = "RpoE", "sigma54" = "RpoN", "sigma28" = "FliA", "sigma19" = "FecI")
min_markers = 3   # markers (or non-defense iModulon members) found in the genome, as min_set_size in 0-prep-gene-sets.R
set.seed(1)

# Sigma factor iModulons of the other compendia: named after a sigma factor (or its regulon) in the compendium's iModulon
# table; iModulons named after a sigma factor but capturing something else are left out (P. aeruginosa "Sigma-70":
# prophages; S. elongatus SG_10: the sigma factor gene alone; S. enterica rpoN-associated: 3 genes)
sigma_imodulons = tribble(
  ~genome,         ~set_name,      ~sigma_factor,
  "acinetobacter", "RpoH",         "RpoH",
  "bacillus",      "SigB-1",       "SigB",
  "bacillus",      "SigB-2",       "SigB",
  "bacillus",      "SigB-3",       "SigB",
  "bacillus",      "SigD",         "SigD",
  "bacillus",      "SigE",         "SigE",
  "bacillus",      "SigI",         "SigI",
  "bacillus",      "SigK",         "SigK",
  "bacillus",      "SigM",         "SigM",
  "bacillus",      "SigV",         "SigV",
  "bacillus",      "SigW",         "SigW",
  "ecoli",         "RpoS",         "RpoS",
  "ecoli",         "RpoH",         "RpoH",
  "ecoli",         "RpoE",         "RpoE",
  "ecoli",         "FliA",         "FliA",
  "mycobacterium", "SigH",         "SigH",
  "mycobacterium", "Rv1828/SigH",  "SigH",
  "mycobacterium", "SigK",         "SigK",
  "mycobacterium", "SigC",         "SigC",
  "mycobacterium", "SigD",         "SigD",
  "paeruginosa",   "RpoS-1",       "RpoS",
  "paeruginosa",   "RpoS-2",       "RpoS",
  "paeruginosa",   "RpoH",         "RpoH",
  "paeruginosa",   "RpoN",         "RpoN",
  "paeruginosa",   "PvdS",         "PvdS",
  "pputida",       "PydR/RpoS",    "RpoS",
  "pputida",       "PvdS",         "PvdS",
  "pputida",       "FliA",         "FliA",
  "salmonella",    "rpoS",         "RpoS",
  "salmonella",    "rpoH",         "RpoH",
  "salmonella",    "rpoE",         "RpoE",
  "salmonella",    "rpoN",         "RpoN",
  "salmonella",    "fliA",         "FliA",
  "synechococcus", "sigA2/rpoD2",  "SigA2",
)

# Markers: genes whose annotated promoters all use one alternative sigma factor -----
# (TUs whose gene names and b-numbers do not pair up, i.e. with genes
# lacking a b-number, are left out)

regulondb = read_tsv(regulondb_tus, comment = "#", col_types = cols(.default = "c")) %>%
  rename_with(~ str_remove(str_trim(.x), "^[0-9]+\\)"))   # header "1)tuId  2)tuName ...": tuGenesNames, sigmaFactor, tfsNames, tuGenesBnumber
markers = regulondb %>%
  transmute(gene_name = str_split(tuGenesNames, ";"), bnumber = str_split(tuGenesBnumber, ";"), sigma = sigmaFactor) %>%
  filter(!is.na(sigma), lengths(gene_name) == lengths(bnumber)) %>%
  unnest(c(gene_name, bnumber)) %>%
  mutate(across(c(gene_name, bnumber), str_trim)) %>%
  distinct() %>%
  group_by(gene_name, bnumber) %>%
  filter(n_distinct(sigma) == 1) %>%
  ungroup() %>%
  distinct(gene_name, bnumber, sigma) %>%
  filter(sigma %in% names(sigma_names)) %>%
  mutate(sigma_factor = unname(sigma_names[sigma]))
markers %>% count(sigma_factor)

# Load input data -----

inputs = load_vignette_inputs()

# E. coli: markers by gene name (Picard-T, names unique in the strain) or b-number (K-12: im_gene_id)
ecoli_markers = bind_rows(
  inputs$gene_gc %>% filter(dataset == "Picard-T", !is.na(gene_name)) %>% group_by(genome, gene_name) %>% filter(n() == 1) %>% ungroup() %>%
    inner_join(markers %>% select(gene_name, bnumber, sigma_factor), by = "gene_name"),
  inputs$gene_gc %>% filter(dataset == "iModulons", genome == "ecoli") %>% select(-gene_name) %>%
    inner_join(markers %>% select(Geneid = bnumber, gene_name, sigma_factor) %>% mutate(bnumber = Geneid), by = "Geneid")) %>%
  transmute(dataset, genome, Geneid, gene_name, bnumber, marker = sigma_factor)
markers = markers %>% left_join(ecoli_markers %>% distinct(dataset, genome, bnumber) %>% count(bnumber, name = "n_genomes"), by = "bnumber") %>%
  mutate(n_genomes = replace_na(n_genomes, 0L))

# Other species: sigma factor iModulons (members from the iModulon membership)
genesets = read_result_table(genesets_file, "genesets") %>% filter(dataset == "iModulons")
sigma_table = sigma_imodulons %>% left_join(genesets %>% select(genome, set_name, set_id, n_genes), by = c("genome", "set_name"))
assertthat::assert_that(!any(is.na(sigma_table$set_id)), msg = "Well, some sigma factor iModulons are not in the gene sets sheet")
imodulon_markers = read_tsv(membership_table, show_col_types = FALSE) %>%
  transmute(genome = reference, set_id = as.integer(iModulon), Geneid = Geneim) %>%
  inner_join(sigma_table %>% select(genome, set_id, marker = set_name), by = c("genome", "set_id")) %>%
  transmute(dataset = "iModulons", genome, Geneid, gene_name = NA_character_, marker)

# Correlations, genome by genome -----

sigma_activity = marker_vignette(inputs, ecoli_markers, min_markers = min_markers, summary = "profile")
imodulon_corr = marker_vignette(inputs, imodulon_markers, min_markers = min_markers, summary = "profile")

summarise_coupling(sigma_activity$systems, samples, centring, method, dataset, marker, adjustment) %>% print(n = 40, width = 250)
summarise_coupling(imodulon_corr$systems, samples, centring, method, adjustment) %>% print(width = 250)

# Write the tables -----

tables = list(markers = markers,
              sigma_markers = sigma_activity$markers %>% rename(sigma_factor = marker) %>% arrange(dataset, genome, sigma_factor, Geneid),
              sigma_activity = sigma_activity$systems %>% rename(sigma_factor = marker),
              sigma_imodulons = sigma_table,
              imodulon_corr = imodulon_corr$systems %>% rename(set_name = marker) %>% left_join(sigma_table %>% select(genome, set_name, sigma_factor), by = c("genome", "set_name")),
              sigma_control = bind_rows(sigma_activity$control %>% mutate(source = "RegulonDB markers"), imodulon_corr$control %>% mutate(source = "sigma iModulon")))
map_int(tables, nrow)
dir.create(dirname(sigma_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, sigma_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
