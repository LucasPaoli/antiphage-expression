# The goal of this script is to correlate defense system expression with DNA damage (SOS) markers (Reviewer 1, 2a), as a
# supplementary figure (revised Figure 3m). Storyline (00-utilities/utilities.R, coupling_tests):
#   - signal: Picard-T across conditions (replicate runs averaged), raw correlations
#   - explanation: the same after removing AT richness (no growth phase adjustment: SOS activity also changes with growth
#     phase, which the raw coupling includes)
#   - controls: E. coli K-12 compendium (PRECISE-1K, more samples), the other iModulons species (generality)
#   - causation: the SOS induction experiment (new RNA-seq; 01-data-preprocessing/04-sos-experiment.R), DESeq2
#     per strain (H2O2 vs untreated; recA from a plasmid vs the empty vector): the LexA regulon (sos_experiment_markers),
#     and each defense system called DE as Figure 3g (00-utilities de_systems: median log2 FC of its genes, Fisher
#     combination of their padj; padj <= 0.05 and |log2 FC| >= 1); |log2 FC| of the defense genes against the other genes
# Markers are tightly regulated LexA targets (low basal expression, strong induction; Sutton et al. 1999, Microbiol Mol
# Biol Rev 63:751) rather than recA, which has a high basal expression: lexA, sulA, umuD, umuC, recN, found by gene
# name (Picard-T: one gene per name and strain, the copy of marker_lengths for lexA). A defense system is the median CLR of its genes; its correlation with
# each marker is summarised as the median across the markers (as Figure 3m), and so is every gene's.
#
# Output: 05-marker-vignettes/sos/suppl-07-sos.xlsx, one sheet per table, read by figure-sos.R
#   sos_markers : marker genes found per genome
#   sos         : per defense system and adjustment, median r across the markers and percentiles (abs, signed, GC-matched)
#   sos_control : the same for non-defense genes, subsampled for display (tests use all genes)
#   sos_example : the example system against the markers, condition means +/- SD of the runs
#   sos_experiment_markers : the SOS experiment, log2 FC and padj of the LexA regulon genes per strain and contrast
#   sos_experiment_genes   : every CDS per strain and contrast (log2 FC, padj, DE status, defense gene or not)
#   sos_experiment_systems : every defense system per strain and contrast (median log2 FC, Fisher padj, DE status)
#   sos_experiment_tests   : per strain and contrast, DE systems, range of their log2 FC, |log2 FC| of defense vs other genes

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

sos_file = paste0(tables_dir, "suppl-07-sos.xlsx")   # output: one sheet per table

tight_markers = c("lexA", "sulA", "umuD", "umuC", "recN")   # tightly regulated LexA targets (Sutton et al. 1999, MMBR 63:751)
min_markers = 2   # genomes with fewer markers found are left out (a median of one gene is not a summary)
sos_example = c(genome = "BDX03", defense_system = "BDX03-contig_5_Druantia_III_2", marker = "markers")   # the example of
              # Figure 3m of the paper (against recA); NULL: the system with the highest |r|
set.seed(1)

# SOS induction experiment (04-sos-experiment.R)
sos_experiment_markers = c("lexA", "recA", "recN", "sulA", "umuD", "umuC", "uvrA", "uvrB", "uvrD")   # LexA regulon genes shown
              # (the tight markers above, recA and the nucleotide excision genes uvrA, uvrB, uvrD; Courcelle et al. 2001, Genetics 158:41)
marker_lengths = c(lexA = 609)   # a marker name Bakta gives to several genes of a strain (lexA: BDX03, NILS04, a second, shorter
              # gene of 327 or 432 bp, likely an S24-family LexA-like repressor): the copy of this length (bp, with the stop codon;
              # lexA of K-12: 202 aa) is kept; any other duplicated name is left out. Picard-T markers and the experiment

keep_marker_copies = function(genes, names, ...){
  # genes: Geneid, gene_name, Length and the grouping columns (...: the strain); the genes named as a marker (names), one
  # per name and strain: the only gene of that name, or the copy of marker_lengths; prints the copies left out
  genes = genes %>% filter(gene_name %in% names) %>%
    group_by(..., gene_name) %>%
    mutate(copies = n(), kept = copies == 1 | (gene_name %in% names(marker_lengths) & Length == marker_lengths[gene_name])) %>%
    mutate(kept = kept & sum(kept) == 1) %>% ungroup()
  left_out = genes %>% filter(!kept) %>% distinct(..., gene_name, Geneid, Length, copies)
  if (nrow(left_out) > 0) { message("Marker copies left out (marker_lengths):"); print(left_out, n = 50, width = 250) }
  genes %>% filter(kept) %>% select(-copies, -kept)
}

# Load input data -----

inputs = load_vignette_inputs()
picardt_lengths = inputs$gene_gc %>% filter(dataset == "Picard-T") %>% distinct(genome) %>% pull() %>%
  set_names() %>% map_dfr(~ read_bakta_cds(paste0(genome_dir, .x, "/", .x, "-bakta/", .x, ".gff3")), .id = "genome") %>%   # 00-utilities
  transmute(genome, Geneid, Length = End - Start + 1)

markers = bind_rows(
  inputs$gene_gc %>% filter(dataset == "Picard-T", !is.na(gene_name)) %>%
    left_join(picardt_lengths, by = c("genome", "Geneid")) %>%
    keep_marker_copies(tight_markers, genome) %>% select(dataset, genome, Geneid, gene_name),
  read_tsv(gff_table, show_col_types = FALSE) %>%
    filter(gene_name %in% tight_markers, !is.na(im_gene_id)) %>%
    distinct(dataset = "iModulons", genome = reference, Geneid = im_gene_id, gene_name))

# Correlations, genome by genome -----

sos = marker_vignette(inputs, markers, min_markers = min_markers, summary = "median r")
summarise_coupling(sos$systems, samples, centring, method, dataset, adjustment) %>% print(width = 250)

# Example: one system against the markers -----

sos_example_values = vignette_example(inputs, sos$systems, markers, sos_example)   # 00-utilities (x: median CLR of the markers)
sos_example_values %>% distinct(genome, defense_system, marker, n_marker_genes, corr_label) %>% print(width = 250)

# SOS induction experiment: does inducing the SOS response change defense system expression? -----

defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>% distinct(reference, defense_system, defense_type, Geneid)
experiment = read_tsv(sos_deseq2_table, show_col_types = FALSE) %>%   # 04-sos-experiment.R
  transmute(reference, contrast, Geneid, gene_name, Length, log2fc = log2FoldChange, padj, status = de_status(log2fc, padj))   # 00-utilities
assertthat::assert_that(all(experiment$contrast %in% sos_contrasts$contrast))

# The LexA regulon genes, one per name and strain
experiment_markers = experiment %>% keep_marker_copies(sos_experiment_markers, reference, contrast) %>%
  mutate(marker_order = match(gene_name, sos_experiment_markers)) %>% arrange(reference, contrast, marker_order) %>%   # figure order
  select(reference, contrast, Geneid, gene_name, marker_order, log2fc, padj, status)

experiment_genes = experiment %>% mutate(defense = Geneid %in% defenses$Geneid) %>% select(reference, contrast, Geneid, gene_name, log2fc, padj, status, defense)
experiment_systems = de_systems(experiment, defenses, contrast) %>%   # 00-utilities (as Figure 3g)
  left_join(defenses %>% distinct(defense_system, defense_type), by = "defense_system")
message(sprintf("defense systems: %d of the %d curated systems of the experiment's strains", n_distinct(experiment_systems$defense_system),
                n_distinct(defenses$defense_system[defenses$reference %in% experiment$reference])))

# Per strain and contrast: the DE systems and the range of their log2 FC; do defense genes change more than the other genes?
# |log2 FC| of the defense genes against the other genes (two-sided Wilcoxon; genes of a system are not independent)
experiment_tests = experiment_systems %>%
  group_by(reference, contrast) %>%
  summarize(n_systems = n(), n_up = sum(status == "up"), n_down = sum(status == "down"),
            system_log2fc_min = min(log2fc, na.rm = TRUE), system_log2fc_max = max(log2fc, na.rm = TRUE), .groups = "drop") %>%
  left_join(experiment_genes %>% filter(!is.na(log2fc)) %>% group_by(reference, contrast) %>%
              summarize(n_defense_genes = sum(defense), n_other_genes = sum(!defense),
                        median_abs_log2fc_defense = median(abs(log2fc[defense])), median_abs_log2fc_other = median(abs(log2fc[!defense])),
                        p_value = wilcox.test(abs(log2fc[defense]), abs(log2fc[!defense]))$p.value, .groups = "drop"),
            by = c("reference", "contrast")) %>%
  mutate(p_adjusted = p.adjust(p_value, "BH"))
experiment_markers %>% select(reference, contrast, gene_name, log2fc) %>% mutate(log2fc = round(log2fc, 1)) %>%
  pivot_wider(names_from = gene_name, values_from = log2fc) %>% print(width = 250)
print(experiment_tests, width = 250)

# Write the tables -----

tables = list(sos_markers = sos$markers %>% arrange(dataset, genome, gene_name), sos = sos$systems, sos_control = sos$control,
              sos_example = sos_example_values, sos_experiment_markers = experiment_markers, sos_experiment_genes = experiment_genes,
              sos_experiment_systems = experiment_systems, sos_experiment_tests = experiment_tests)
map_int(tables, nrow)
dir.create(dirname(sos_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, sos_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
