# The goal of this script is to check Supplementary Table 1 against the inputs it was curated from, so that the table
# can be the pipeline's one source of the defense annotation without drifting from them. Every check is an assertion:
# the script is silent when the table holds, and stops on the first disagreement with the rows that differ.
#
# Three things are checked, all of which the figure scripts used to recompute for themselves:
#   1. the "genomad" column of the two islands tabs against the two contig overviews (the same contig is classed twice
#      in the table, so the two copies must agree)
#   2. "system_localization" against the geNomad proviruses, the contig classes and the gene coordinates: prophage when
#      any gene of the system lies inside a provirus, else the class of its contig, else unknown
#   3. "element" against the same: the provirus a prophage system sits in, the contig of a plasmid system, else blank
# and, as cheap structural checks, that "defense_genes_count" matches the genes listed, that every defense gene is
# placed, and that every "defense_annotation" has a row in the effectors tab.
#
# Inputs: Supplementary Table 1 (suppl_table_1_ss), the Bakta GFF3 and geNomad summary of each Picard-T genome
# (genome_dir) and of each compendium genome (imodulons_genome_dir), and gff_table for the iModulons coordinates.
# Output: messages only. Run it after editing the table, and from tests/run-tests.R (block "st1").

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

report = function(label, bad, ...){
  # Assert that a tibble of disagreements is empty, printing the first rows of it when it is not. width = Inf because the
  # columns that disagree are long ids (a provirus name, a Geneid) that a narrow header truncates to their common prefix,
  # which hides the disagreement the report exists to show
  if (nrow(bad) == 0) return(message(sprintf("  %-46s ok", label)))
  print(bad, n = 40, width = Inf)
  assertthat::assert_that(FALSE, msg = sprintf("Well, %s: %d disagreement(s), see above", label, nrow(bad)))
}

provirus_intervals = function(summary_dir, prefix){
  # The prophage elements of one genome, as read_genomad returns them (00-utilities/regulators.R)
  if (!dir.exists(summary_dir)) { warning("No geNomad folder: ", summary_dir); return(tibble()) }
  read_genomad(summary_dir, prefix) %>% filter(element_class == "prophage") %>%
    distinct(contig, element, element_start, element_end)
}

plasmid_contigs_of = function(summary_dir, prefix){
  # The plasmid contigs of one genome, by the same reader
  if (!dir.exists(summary_dir)) return(tibble())
  read_genomad(summary_dir, prefix) %>% filter(element_class == "plasmid") %>% distinct(contig = element)
}

localization_of = function(defenses, cds, proviruses, contigs){
  # The rule both Figure 1 scripts applied before the column existed, one row per system
  defenses %>%
    left_join(cds, by = c("reference", "Geneid")) %>%
    left_join(proviruses, by = c("reference", "contig"), relationship = "many-to-many") %>%
    mutate(in_element = !is.na(element) & start >= element_start & end <= element_end) %>%
    group_by(reference, defense_system) %>%
    # in_element keeps a name of its own: summarize() evaluates its arguments in order, so a summary named in_provirus
    # would already have replaced the per-gene vector with one value by the time element[] subsets on it, and
    # element[TRUE] recycles to the first provirus of the contig rather than the one holding the gene
    summarize(in_provirus = any(in_element), unplaced = any(is.na(start)),
              provirus = first(na.omit(element[in_element])), contig = first(na.omit(contig)), .groups = "drop") %>%
    left_join(contigs, by = c("reference", "contig")) %>%
    mutate(expected_localization = case_when(in_provirus ~ "prophage", !is.na(genomad) ~ genomad, .default = "unknown"),
           expected_element = case_when(in_provirus ~ provirus, expected_localization == "plasmid" ~ contig,
                                        .default = NA_character_))
}

# Load the table -----

st1 = function(sheet, col_types = "c") read_curated(ss = suppl_table_1_ss, sheet = sheet, col_types = col_types)

picardt_defenses = st1("Picard-T defenses")
imodulons_defenses = st1("iModulons defenses")
picardt_islands = st1("Picard-T defense islands")
imodulons_islands = st1("iModulons defense islands")
effectors = st1("Defense effectors")
contigs_of = function(sheet) st1(sheet) %>%
  transmute(reference = as.character(reference), contig = as.character(contig), genomad = as.character(genomad))
picardt_contigs = contigs_of("Picard-T contig overview")
imodulons_contigs = contigs_of("iModulons contig overview")
message(sprintf("Supplementary Table 1: %d Picard-T genes in %d systems, %d iModulons genes in %d systems",
                nrow(picardt_defenses), n_distinct(paste(picardt_defenses$reference, picardt_defenses$defense_system)),
                nrow(imodulons_defenses), n_distinct(paste(imodulons_defenses$reference, imodulons_defenses$defense_system))))

# 1. The genomad column of the islands tabs against the contig overviews -----

message("Contig classes, islands tabs against the contig overviews:")
for (set in list(list("Picard-T", picardt_islands, picardt_contigs), list("iModulons", imodulons_islands, imodulons_contigs))) {
  bad = set[[2]] %>% distinct(reference, contig = Chr, islands_genomad = genomad) %>%
    left_join(set[[3]], by = c("reference", "contig")) %>%
    filter(is.na(genomad) | islands_genomad != genomad)
  report(paste(set[[1]], "islands genomad"), bad)
}

# 2 & 3. system_localization and element against the geNomad output -----

# These need the genomes themselves, which the test data does not carry: the checks above and below do not, so they run
# either way and this section says what it skipped
strains = sort(unique(picardt_defenses$reference))
references = sort(unique(imodulons_defenses$reference))
have_genomes = dir.exists(genome_dir) && dir.exists(imodulons_genome_dir) && file.exists(gff_table)

if (!have_genomes) {
  message("Localization and element: skipped, no genome folders (genome_dir, imodulons_genome_dir, gff_table)")
} else {
  picardt_cds = map_dfr(set_names(strains), ~ read_bakta_cds(paste0(genome_dir, .x, "/", .x, "-bakta/", .x, ".gff3")),   # 00-utilities
                        .id = "reference") %>%
    transmute(reference, Geneid, contig = Chr, start = Start, end = End)
  picardt_proviruses = map_dfr(set_names(strains),
                               ~ provirus_intervals(paste0(genome_dir, .x, "/", .x, "-genomad/", .x, "_summary/"), .x),
                               .id = "reference")

  imodulons_cds = read_tsv(gff_table, show_col_types = FALSE) %>% filter(!is.na(im_gene_id)) %>%
    transmute(reference, Geneid = im_gene_id, contig = seqid, start, end)
  imodulons_proviruses = map_dfr(set_names(references), function(s){
    assembly = imodulons_genomes_dict[[s]]
    provirus_intervals(paste0(imodulons_genome_dir, s, "/", assembly, "/", assembly, "-genomad/", assembly, "_summary/"), assembly)
  }, .id = "reference")
  message(sprintf("%d Picard-T proviruses, %d iModulons proviruses", nrow(picardt_proviruses), nrow(imodulons_proviruses)))

  message("Localization and element, against the geNomad output:")
  sets = list(
    list("Picard-T", picardt_defenses %>% distinct(reference, defense_system, Geneid, system_localization, element),
         picardt_cds, picardt_proviruses, picardt_contigs),
    list("iModulons", imodulons_defenses %>% distinct(reference, defense_system, Geneid = imodulons_gene_Id,
                                                      system_localization, element),
         imodulons_cds, imodulons_proviruses, imodulons_contigs))
  for (set in sets) {
    computed = localization_of(set[[2]] %>% distinct(reference, defense_system, Geneid), set[[3]], set[[4]], set[[5]]) %>%
      left_join(set[[2]] %>% distinct(reference, defense_system, system_localization, element), by = c("reference", "defense_system"))
    report(paste(set[[1]], "every defense gene placed"), computed %>% filter(unplaced))
    report(paste(set[[1]], "system_localization"),
           computed %>% filter(system_localization != expected_localization) %>%
             select(reference, defense_system, system_localization, expected_localization))
    report(paste(set[[1]], "element"),
           computed %>% filter(coalesce(element, "") != coalesce(expected_element, "")) %>%
             select(reference, defense_system, element, expected_element))
  }
}

# Structural checks -----

message("Structure:")
for (set in list(list("Picard-T", picardt_defenses), list("iModulons", imodulons_defenses))) {
  bad = set[[2]] %>% group_by(reference, defense_system) %>%
    summarize(declared = as.numeric(first(defense_genes_count)), listed = n(), .groups = "drop") %>%
    filter(declared != listed)
  report(paste(set[[1]], "defense_genes_count"), bad)
  report(paste(set[[1]], "defense contigs are in the overview"),
         set[[2]] %>% distinct(reference, contig = Chr) %>%
           anti_join(if (set[[1]] == "Picard-T") picardt_contigs else imodulons_contigs, by = c("reference", "contig")))
}
report("every defense_annotation has an effector",
       bind_rows(picardt_defenses %>% distinct(defense_annotation), imodulons_defenses %>% distinct(defense_annotation)) %>%
         distinct() %>% filter(!is.na(defense_annotation)) %>%
         anti_join(effectors %>% distinct(defense_annotation), by = "defense_annotation"))
report("island systems are in the defenses tabs",
       bind_rows(picardt_islands %>% filter(!is.na(defense_system)) %>% distinct(reference, defense_system) %>%
                   anti_join(picardt_defenses %>% distinct(reference, defense_system), by = c("reference", "defense_system")),
                 imodulons_islands %>% filter(!is.na(defense_system)) %>% distinct(reference, defense_system) %>%
                   anti_join(imodulons_defenses %>% distinct(reference, defense_system), by = c("reference", "defense_system"))))

message("Supplementary Table 1: every check passed")
