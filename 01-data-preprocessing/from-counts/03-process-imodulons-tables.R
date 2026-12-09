# The goal of this script is to rebuild three of the iModulons tables the pipeline reads, from the iModulonDB files
# and the reference genomes: the gene coordinates (gff_table), the iModulon of every gene (membership_table) and the
# TRN of every compendium (trn_table). It is the corresponding part of iModulons-db-figures/data-process-imodulons.R
# of the paper repository, with the paths and the dictionaries of this one.
#
# The third of the three steps this folder contributes to run-all.R, and the one run-all.R skips when the compendia
# are not on the machine, reading the deposited tables instead: see 01-process-transcripto.R. Running it overwrites
# inputs of the iModulons
# writes into preprocessing_dir, which the iModulons scripts then read in place of the published tables
# (paper_table, 00-utilities).
#
# The fourth table of that script, IMODULONS-DEFENSES-SUMMARY (defenses_table), is not rebuilt here: it comes from a
# DefenseFinder run on the same genomes and stays an input of the deposit. The fifth, the expression table, is rebuilt
# by 01-data-preprocessing/02-data-process-imodulons-uncentred.R from the uncentred matrices.
#
# The gene ids of the compendia are not the ones of the genome annotations: a compendium names its genes by locus tag,
# by old locus tag or by protein id, depending on the species, so every gene of a gff is matched to the expression
# table by whichever of the three it carries (im_gene_id). Where two annotated features match one compendium gene, the
# longest is kept, as the paper does.
#
# Inputs: the iModulonDB datasets (data_dir, one folder per compendium: gene_presence_list.csv, trn.csv, log_tpm.csv),
#   the reference genomes (imodulons_genome_dir: {species}/{assembly}/{assembly}-genomic.gff)
# Outputs (preprocessing_dir, read as gff_table, membership_table and trn_table): IMODULONS-SUMMARY-GFFs.tsv.gz,
#   IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz, IMODULONS-SUMMARY-TRNs.tsv.gz

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

output_names = c(gff = "IMODULONS-SUMMARY-GFFs.tsv.gz", membership = "IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz",
                 trn = "IMODULONS-SUMMARY-TRNs.tsv.gz", index = "IMODULONS-COMPENDIUM-INDEX.tsv.gz")   # read as gff_table, ...
output_files = setNames(paste0(preprocessing_dir, output_names), names(output_names))   # paste0 drops the names

# One row per annotated feature of one genome, with the attributes the matching needs
read_genome_gff = function(species){
  assembly = imodulons_genomes_dict[[species]]
  file = paste0(imodulons_genome_dir, species, "/", assembly, "/", assembly, "-genomic.gff")
  if (!file.exists(file)) { warning("No gff for ", species, " (", file, ")"); return(tibble()) }
  attribute = function(x, tag) if_else(str_detect(x, tag), str_remove_all(x, paste0(".*", tag, "|;.*")), NA_character_)
  # The gff read as the tab separated file it is, as read_bakta_features() does, so that ape is not a dependency
  lines = readLines(file, warn = FALSE)
  fasta = which(str_starts(lines, "##FASTA"))
  if (length(fasta) > 0) lines = lines[seq_len(fasta[1] - 1)]
  gff = tibble(line = lines) %>%
    filter(!str_starts(line, "#"), str_count(line, "\t") == 8) %>%
    separate(line, into = c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"), sep = "\t") %>%
    mutate(start = as.integer(start), end = as.integer(end)) %>%
    mutate(id = str_remove_all(attributes, "ID=cds-|ID=gene-|;.*"),
           gene = if_else(str_detect(attributes, "Parent="), str_remove_all(attributes, ".*Parent=gene-|;.*"), NA_character_),
           locus_tag = attribute(attributes, ";locus_tag="),
           old_locus_tag = attribute(attributes, ";old_locus_tag="),
           gene_name = attribute(attributes, "gene="),
           gene_product = attribute(attributes, "product="))
  # The locus tags of a few annotations carry a prefix before an escaped comma
  proteins = gff %>%
    filter(type %in% c("CDS", "pseudogene")) %>%
    mutate(protein = if_else(type == "CDS", id, NA_character_),
           gene = if_else(type == "pseudogene", id, gene)) %>%
    select(seqid, start, end, strand, gene, protein, gene_name, gene_product)
  genes = gff %>%
    filter(type %in% c("gene", "pseudogene")) %>%
    transmute(seqid, start, end, strand,
              locus_tag = str_remove(locus_tag, ".*%2C"), old_locus_tag = str_remove(old_locus_tag, ".*%2C"))
  left_join(proteins, genes, by = c("seqid", "start", "end", "strand")) %>% mutate(reference = species, .before = 1)
}

# One row per gene of one compendium, from one of its csv files
read_dataset_csv = function(species, file, select_columns){
  path = paste0(data_dir, imodulons_dataset_dict[[species]], "/", file)
  if (!file.exists(path)) { warning("No ", file, " for ", species, " (", path, ")"); return(tibble()) }
  # unique_quiet: the first column of these csv files has no header, and the default repair names it ...1 and says so,
  # once per file, which is thirty lines of "New names:" around the messages that matter. Same names, same data
  read_csv(path, show_col_types = FALSE, name_repair = "unique_quiet") %>% select_columns() %>%
    mutate(reference = species, .before = 1)
}

# Load input data -----

species = names(imodulons_dataset_dict)
message(sprintf("%d compendia: %s", length(species), paste(species, collapse = ", ")))

# Stop here rather than write empty tables. read_dataset_csv warns and returns nothing for a compendium it cannot find,
# so without the compendia every table below is empty, and imodulons_table prefers preprocessing_dir: an empty
# membership table would silently replace the deposited one for every script downstream. A tree with the deposit and no
# compendia is the ordinary case (deposit/README.md: the compendia are only needed to check this script), and run-all.R skips
# this step there.
readable = species[file.exists(paste0(data_dir, imodulons_dataset_dict[species], "/gene_presence_list.csv"))]
if (length(readable) == 0)
  stop("no compendium under ", data_dir, ": nothing to rebuild, and the tables already in the deposit would be
",
       "  replaced by empty ones. Fetch them with 01-data-preprocessing/fetch-imodulondb.R, or set REVISIONS_IMODULONDB,
",
       "  or leave this step out: the deposit ships the tables it writes.")
if (length(readable) < length(species))
  warning("only ", length(readable), " of ", length(species), " compendia are under ", data_dir, ": ",
          paste(setdiff(species, readable), collapse = ", "), " are missing from the tables this writes")

# The compendia of the uncentred chain, for the index only: a dataset 02 reads and this dictionary does not name. The
# sheet is only needed for that, so a tree without it still indexes the dictionary's compendia.
uncentred_sources = paste0(revisions_dir, "01-data-preprocessing/IMODULONS-UNCENTRED-SOURCES.xlsx")
uncentred_datasets = if (!file.exists(uncentred_sources)) {
  message("No ", uncentred_sources, ": only the compendia of imodulons_dataset_dict are indexed")
  tibble(reference = character(), dataset = character())
} else readxl::read_excel(uncentred_sources, sheet = "sources", col_types = "text") %>%
  distinct(reference, dataset) %>%
  filter(!dataset %in% imodulons_dataset_dict)
if (nrow(uncentred_datasets) > 0)
  message(sprintf("%d compendium only in the uncentred sources, indexed too: %s",
                  nrow(uncentred_datasets), paste(uncentred_datasets$dataset, collapse = ", ")))

# The gene ids the expression table uses, read from the compendia themselves (log_tpm.csv, first column)
expression_ids = map_dfr(species, ~ read_dataset_csv(.x, "log_tpm.csv", function(x) tibble(im_gene_id = x[[1]])))
assertthat::assert_that(nrow(expression_ids) > 0, msg = "Well, no log_tpm.csv was read: check data_dir and imodulons_dataset_dict")
message(sprintf("%d gene ids in the compendia", nrow(expression_ids)))

gff = map_dfr(species, read_genome_gff)
assertthat::assert_that(nrow(gff) > 0, msg = "Well, no gff was read: check imodulons_genome_dir and imodulons_genomes_dict")

# gff_table: the coordinates of every gene the compendia measure -----

# Each annotated feature takes the id the compendium of its species knows it by, and the longest feature wins when two
# match the same gene. Per species, which is where this differs from the published table: that one asked whether an id
# was in the pool of all eleven compendia (gene %in% imodulons_expression$im_gene_id) and deduplicated on the id alone,
# so an E. coli feature could be diverted to an id belonging to another species and leave a different, sometimes
# shorter, feature to win its b-number. It moves 14 coordinates of 56,909 (00-utilities/compare-rebuilt.R)
ids_by_species = split(expression_ids$im_gene_id, expression_ids$reference)
known = function(reference, value) map2_lgl(reference, value, ~ !is.na(.y) && .y %in% ids_by_species[[.x]])

gff_matched = gff %>%
  mutate(im_gene_id = case_when(known(reference, gene) ~ gene,
                                known(reference, protein) ~ protein,
                                known(reference, old_locus_tag) ~ old_locus_tag,
                                .default = NA_character_),
         length = end - start + 1, .before = 5)
gff_matched %>% filter(is.na(im_gene_id)) %>% count(reference, name = "features_without_a_compendium_gene") %>% print(n = 20)

gff_nona = gff_matched %>%
  filter(!is.na(im_gene_id)) %>%
  arrange(desc(length), seqid, start, end) %>%       # seqid, start, end: so that equal-length features break the tie
  filter(!duplicated(paste(reference, im_gene_id)))   # the same way whatever order the gffs were read in
message(sprintf("gff_table: %d genes of %d species", nrow(gff_nona), n_distinct(gff_nona$reference)))
expression_ids %>%
  anti_join(gff_nona, by = c("reference", "im_gene_id")) %>%
  count(reference, name = "compendium_genes_without_an_annotation") %>% print(n = 20)

# membership_table and trn_table -----

# A gene can have several regulators, and trn_table collapses them into one semicolon-separated value per gene, as the
# paper's table holds them. A gene can also be in several iModulons, and membership_table is NOT collapsed that way: it
# keeps one row per gene and iModulon, with the gene in a column named Geneim, because that is the table the paper
# published and what the four scripts that read it take:
#   transmute(reference, set_id = as.integer(iModulon), Geneid = Geneim)
# in 03-gene-sets, 04-imodulons, 05-marker-vignettes/sigma-factors and 06-at-rich-silencing/salt. A collapsed "0;3" is
# not an integer, and a collapsed table has no Geneim to take the gene from.
membership = map_dfr(species, ~ read_dataset_csv(.x, "gene_presence_list.csv", function(x) x %>% select(iModulon, Geneim = Gene))) %>%
  distinct(reference, iModulon, Geneim) %>%
  arrange(reference, iModulon, Geneim)
message(sprintf("membership_table: %d gene and iModulon pairs, %d genes of %d species", nrow(membership),
                n_distinct(paste(membership$reference, membership$Geneim)), n_distinct(membership$reference)))

trn = map_dfr(species, ~ read_dataset_csv(.x, "trn.csv", function(x)
  if (all(c("regulator", "gene_id") %in% names(x))) x %>% select(regulator, im_gene_id = gene_id) else x)) %>%
  group_by(reference, im_gene_id) %>%
  summarize(regulator = paste0(regulator, collapse = ";"), .groups = "drop")
message(sprintf("trn_table: %d genes of %d species", nrow(trn), n_distinct(trn$reference)))

# membership names its gene column Geneim, trn names it im_gene_id, so each says which one to join on
for (tbl in list(list("membership", membership %>% transmute(reference, im_gene_id = Geneim)), list("trn", trn)))
  message(sprintf("  %s: %d of its genes are in no compendium", tbl[[1]],
                  nrow(anti_join(distinct(tbl[[2]]), expression_ids, by = c("reference", "im_gene_id")))))

# Write the tables -----

dir.create(preprocessing_dir, showWarnings = FALSE, recursive = TRUE)
for (x in list(list(gff_nona, "gff"), list(membership, "membership"), list(trn, "trn"))) {
  write_tsv(x[[1]], output_files[[x[[2]]]]); message("written: ", output_files[[x[[2]]]])
}

# imodulons_index_table: the gene ids and the sample ids of every compendium, read from its log_tpm.csv (first column
# and header). One matrix at a time, because they do not all fit in memory together.
index_one = function(reference, dataset){
  path = paste0(data_dir, dataset, "/log_tpm.csv")
  if (!file.exists(path)) { warning("No log_tpm.csv for ", dataset, " (", path, ")"); return(tibble()) }
  wide = read_csv(path, show_col_types = FALSE, name_repair = "minimal") %>% dplyr::rename(im_gene_id = 1)
  samples = setdiff(names(wide), "im_gene_id")
  message(sprintf("  %-26s %d genes, %d samples", dataset, nrow(wide), length(samples)))
  bind_rows(tibble(reference, dataset, kind = "gene", id = as.character(wide$im_gene_id)),
            tibble(reference, dataset, kind = "sample", id = samples))
}
index = bind_rows(
  map2_dfr(names(imodulons_dataset_dict), unname(imodulons_dataset_dict), index_one),
  map2_dfr(uncentred_datasets$reference, uncentred_datasets$dataset, index_one))
write_tsv(index, output_files[["index"]])
message(sprintf("written: %s (%d gene and sample ids)", output_files[["index"]], nrow(index)))
