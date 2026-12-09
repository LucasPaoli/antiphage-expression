# The goal of this script is to redo the growth analysis of Figure 3i (defense systems vs growth markers) on the revised
# co-expression, as a self-standing supplementary figure. Storyline (00-utilities/utilities.R, coupling_tests):
#   - signal: Picard-T across conditions (replicate runs averaged), raw correlations
#   - explanation: the same after removing AT richness (the AT-rich gene profile)
#   - controls: E. coli K-12 compendium (PRECISE-1K, more samples), and the other iModulons species (generality)
# Growth markers are the 40 genes of Figure 3i (ribosomal proteins, translation and replication genes whose expression
# scales with growth rate), found by gene name (Picard-T: names unique in the strain). The marker profile is their
# median CLR; a defense system is the median CLR of its genes. For each system: r with the marker profile, and the three
# questions (coupling, specificity, direction; also against genes of the same GC content decile).
#
# Output: 05-marker-vignettes/growth/suppl-08-growth.xlsx, one sheet per table, read by figure-growth.R
#   growth_markers : marker genes found per genome
#   growth         : per defense system and adjustment, r and percentiles (abs, signed, GC-matched)
#   growth_control : r of non-defense genes with the marker profile, subsampled for display (tests use all genes)
#   growth_example : one system against the marker profile, condition means +/- SD of the runs (00-utilities vignette_example)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

growth_file = paste0(tables_dir, "suppl-08-growth.xlsx")   # output: one sheet per table

# Growth markers of Figure 3i (figure-3i-correlations-growth.R of the paper)
growth_markers = c("rplV", "rplD", "rplC", "rpsC", "rpsS", "rplB", "rplP", "rplE", "rplX", "rimM", "rplF", "rplN", "rpsH", "rpsE", "rpsQ", "rplR", "rpsD", "secY", "rplQ", "rplO", "rpsM", "rpoA", "rpsK", "rplA", "rplK", "rplM", "rplJ", "pnp", "mnmC", "rpsG", "tig", "nusG", "tsf", "rpsI", "truB", "purB", "gyrA", "rbfA", "spoU", "rpsB")
min_markers = 10   # genomes with fewer markers found are left out (gene names missing from the annotation)
growth_example = c(genome = "IAI46", defense_system = "IAI46-contig_1_Mokosh_TypeII_7", marker = "markers")   # the example of
                   # Figure 3i of the paper; NULL: the system with the highest |r|
set.seed(1)

# Load input data -----

inputs = load_vignette_inputs()

markers = bind_rows(
  inputs$gene_gc %>% filter(dataset == "Picard-T", !is.na(gene_name)) %>%
    group_by(genome, gene_name) %>% filter(n() == 1) %>% ungroup() %>%   # names unique in the strain
    filter(gene_name %in% growth_markers) %>% select(dataset, genome, Geneid, gene_name),
  read_tsv(gff_table, show_col_types = FALSE) %>%
    filter(gene_name %in% growth_markers, !is.na(im_gene_id)) %>%
    distinct(dataset = "iModulons", genome = reference, Geneid = im_gene_id, gene_name))

# Correlations, genome by genome -----

growth = marker_vignette(inputs, markers, min_markers = min_markers, summary = "profile")
summarise_coupling(growth$systems, samples, centring, method, dataset, adjustment) %>% print(width = 250)

# Write the tables -----

growth_example_values = vignette_example(inputs, growth$systems, markers, growth_example)   # 00-utilities
growth_example_values %>% distinct(genome, defense_system, marker, n_marker_genes, corr_label) %>% print(width = 250)

tables = list(growth_markers = growth$markers %>% arrange(dataset, genome, gene_name), growth = growth$systems, growth_control = growth$control,
              growth_example = growth_example_values)
map_int(tables, nrow)
dir.create(dirname(growth_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, growth_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
