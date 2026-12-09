# The goal of this script is to test whether defense system expression follows quorum sensing (Reviewer 1, 2b; Figure 3j
# of the paper), as a self-standing supplementary figure. Storyline (00-utilities/utilities.R, coupling_tests):
#   - signal: Picard-T across conditions (replicate runs averaged), raw correlations
#   - explanation: the same after removing AT richness (no growth phase adjustment: QS signals accumulate with cell
#     density, so the coupling includes the Expo / ON switch, which alone makes stationary-phase genes look QS-driven)
#   - controls: the iModulons species with canonical AHL / PQS systems (no QS markers in the E. coli K-12 compendium
#     analysis: E. coli has no AHL synthase)
# Markers: Picard-T, the QS genes curated for Figure 3j (Google Sheet, tab "QS Genes"; AI-2 lsr genes); iModulons,
# autoinducer synthase genes (themselves induced by their signal: positive feedback). The marker profile is their median
# CLR; a defense system is the median CLR of its genes.
#
# Output: 05-marker-vignettes/qs/suppl-06-qs.xlsx, one sheet per table, read by figure-qs.R
#   qs_markers : marker genes used per genome
#   qs         : per defense system and adjustment, r and percentiles (abs, signed, GC-matched)
#   qs_control : r of non-defense genes with the marker profile, subsampled for display (tests use all genes)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

qs_file = paste0(tables_dir, "suppl-06-qs.xlsx")   # output: one sheet per table

# iModulons QS markers: autoinducer synthase genes, which are themselves induced by quorum sensing (positive feedback)
imodulons_qs_markers = tribble(
  ~genome,         ~Geneid,      ~gene_name,
  "paeruginosa",   "PA1432",     "lasI",   # Las system
  "paeruginosa",   "PA3476",     "rhlI",   # Rhl system
  "paeruginosa",   "PA0996",     "pqsA",   # PQS system (pqsABCDE operon)
  "acinetobacter", "ABUW_3776",  "abaI",   # AHL synthase (annotated cepI in the AB5075 GFF)
  "psyringae",     "PSPTO_3864", "psyI",   # AHL synthase of P. syringae pv. tomato DC3000
)
min_markers = 1   # curated markers: one is enough
qs_example = c(genome = "NILS04", defense_system = "NILS04-contig_1_Mokosh_Type_I_A_7", marker = "markers")   # the example of
             # Figure 3j of the paper; NULL: the system with the highest |r|
set.seed(1)

# Load input data -----

inputs = load_vignette_inputs()

markers = bind_rows(
  read_curated(ss = suppl_table_2_ss, sheet = "QS Genes", col_types = "c") %>%
    distinct(dataset = "Picard-T", genome = strain, Geneid) %>%
    left_join(inputs$gene_gc %>% filter(dataset == "Picard-T") %>% select(genome, Geneid, gene_name), by = c("genome", "Geneid")),
  imodulons_qs_markers %>% mutate(dataset = "iModulons", .before = 1))

# Correlations, genome by genome -----

qs = marker_vignette(inputs, markers, min_markers = min_markers, summary = "profile")
summarise_coupling(qs$systems, samples, centring, method, dataset, adjustment) %>% print(width = 250)

# Write the tables -----

qs_example_values = vignette_example(inputs, qs$systems, markers, qs_example)   # 00-utilities
qs_example_values %>% distinct(genome, defense_system, marker, n_marker_genes, corr_label) %>% print(width = 250)

tables = list(qs_markers = qs$markers %>% arrange(dataset, genome, Geneid), qs = qs$systems, qs_control = qs$control,
              qs_example = qs_example_values)
map_int(tables, nrow)
dir.create(dirname(qs_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, qs_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
