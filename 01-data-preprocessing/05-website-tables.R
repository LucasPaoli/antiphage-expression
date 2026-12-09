# The goal of this script is to write the two tables the website reads: one row per defense system for the table page,
# and one row per transcription unit and run for the per-system pages. Everything comes from tables already written by
# the pipeline, so this script only reshapes and joins; it computes no new statistic.
#
# Run order: it needs the transcription units, so it runs after 02-transcriptional-units/04-defense-tu-tables.R even
# though it sits in this folder, and run-all.R places it there. Run on its own beforehand it stops with a message
# naming the script to run first.
#
# Naming: every identifier is the one the pipeline uses, so that a page can be joined back to any other table without a
# dictionary: the system is its defense_system id (ECOR-46-contig_2_CBASS_I_1), the strain its reference (ECOR-46), the
# unit its OpDetect id (ECOR-46-TU0946), a gene its Bakta locus tag (ECOR-46-contig_2_344), and a run its accession
# (B3-M4-R1-ON). Only two things are rewritten for readability: the growth phase (phase_dict, Expo and ON spelled out)
# and the medium, which is given as its code, as the label of medium_dict and as the rank that orders the conditions.
# Within a system the units also carry a short label, TU1, TU2 ... by genomic position, since the OpDetect ids are
# genome-wide and do not say which unit of a system comes first.
#
# Outputs (website_dir: results/website/)
#   systems.tsv    : one row per system. median_clr is the median over the runs of the system profile (the median CLR of
#                    its genes in that run); clr_spread is the same profile computed per condition (replicate runs
#                    averaged, as everywhere else in the pipeline) and taken as the highest minus the lowest condition.
#   expression.tsv : one row per transcription unit and run, with the TU profile (median CLR of the genes of that unit).
#                    Genes of a system with no OpDetect call (a contig below min_contig_len carries no units) are
#                    grouped into one further unit, with tu_id missing and a tu_label of its own, so that no system
#                    loses its genes: group on system_id and tu_label, which are always present.

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")   # 04-defense-tu-tables.R
output_dir = website_dir   # 00-utilities: the two tables the interactive site reads
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

phase_dict = c("Expo" = "exponential", "ON" = "overnight")   # spelled out for the website, in the wording of the paper
condition_order_dict = set_names(seq_along(medium_dict), names(medium_dict))   # 00-utilities medium_dict: M1, M2, M4 ...

# Load input data -----

assertthat::assert_that(file.exists(defense_tus_file),
                        msg = paste("Well, the transcription units are missing:", defense_tus_file,
                                    "- run 02-transcriptional-units/04-defense-tu-tables.R first"))
systems_in = readxl::read_excel(defense_tus_file, sheet = "systems")
genes_in = readxl::read_excel(defense_tus_file, sheet = "genes")
runs = picardt_expression("runs")              # reference, sample (run accession), condition, phase, Geneid, clr
conditions = picardt_expression("conditions")  # the same with the replicate runs averaged

# The genes of each system and their transcription unit -----

genes = genes_in %>%
  filter(defense_gene) %>%
  transmute(reference, system_id = sys_id, Geneid, tu_id, Start,
            gene_label = coalesce(str_remove(defense_annotation, "^.*__"), gene_name, Geneid))

units = genes %>%
  # a gene with no OpDetect call keeps its system's genes together in one unit of its own
  group_by(system_id, unit_key = coalesce(tu_id, paste0(system_id, "-no-tu"))) %>%
  summarize(tu_id = first(tu_id), unit_start = min(Start), n_unit_genes = n(),
            tu_genes = paste0(Geneid, ":", gene_label, collapse = ";"),
            geneids = list(Geneid), .groups = "drop") %>%
  arrange(system_id, unit_start) %>%
  mutate(tu_label = paste0("TU", row_number()), .by = system_id)
no_tu = units %>% filter(is.na(tu_id))
if (nrow(no_tu) > 0)
  message(nrow(no_tu), " system(s) have genes with no transcription unit call, grouped as one unit: ",
          paste(no_tu$system_id, collapse = ", "))

# The profile of each unit, per run -----

unit_profiles = units %>%
  select(system_id, tu_id, tu_label, tu_genes, geneids) %>%
  unnest(geneids) %>%
  inner_join(runs, by = c("geneids" = "Geneid")) %>%
  summarize(clr = median(clr, na.rm = TRUE),
            .by = c(system_id, tu_id, tu_label, tu_genes, reference, sample, condition, phase))

# systems.tsv -----

system_gene_medians = function(expression){
  # the system profile is the median over all its genes, not over its unit medians
  genes %>% select(system_id, Geneid) %>%
    inner_join(expression, by = "Geneid") %>%
    summarize(clr = median(clr, na.rm = TRUE), .by = c(system_id, sample))
}
runs_median = system_gene_medians(runs)
conditions_median = system_gene_medians(conditions)

systems = systems_in %>%
  transmute(system_id = sys_id, strain = reference, type, subtype, n_genes, n_tus) %>%
  left_join(units %>% count(system_id, name = "n_units"), by = "system_id") %>%
  mutate(n_tus = coalesce(n_units, n_tus)) %>% select(-n_units) %>%
  left_join(runs_median %>% summarize(median_clr = median(clr), .by = system_id), by = "system_id") %>%
  left_join(conditions_median %>% summarize(clr_spread = max(clr) - min(clr), .by = system_id), by = "system_id") %>%
  mutate(across(c(median_clr, clr_spread), ~ round(.x, 4))) %>%
  arrange(strain, system_id)
missing = systems %>% filter(is.na(median_clr))
if (nrow(missing) > 0)
  message(nrow(missing), " system(s) have no expression (not in the QC-passed runs of their strain): ",
          paste(missing$system_id, collapse = ", "))

# expression.tsv -----

expression_out = unit_profiles %>%   # not named expression: base::expression is a function
  mutate(medium = str_extract(condition, "M[^-]+"),
         replicate = str_extract(sample, "(?<=-R)[^-]+")) %>%
  transmute(system_id, tu_id, tu_label, tu_genes,
            phase = unname(phase_dict[phase]),
            medium, condition = unname(medium_dict[medium]), condition_order = unname(condition_order_dict[medium]),
            replicate, run_id = sample, clr = round(clr, 4)) %>%
  arrange(system_id, tu_label, condition_order, phase, replicate)

# a run reassigned by the curation keeps the strain code of its label, so a strain can hold two runs of the same medium,
# phase and replicate number: the website should key its points on run_id, and this says when that case arises
clashing = expression_out %>% count(system_id, tu_label, condition, phase, replicate) %>% filter(n > 1)
if (nrow(clashing) > 0)
  message(nrow(clashing), " condition x replicate labels cover more than one run (reassigned runs): key on run_id")

unparsed = expression_out %>% filter(if_any(c(phase, condition, condition_order, replicate), is.na))
assertthat::assert_that(nrow(unparsed) == 0,
                        msg = paste("Well,", nrow(unparsed), "rows did not parse into a medium (medium_dict), a phase",
                                    "(phase_dict) and a replicate, e.g.", paste(head(unique(unparsed$run_id), 3), collapse = ", ")))

# Save -----

write_tsv(systems, paste0(output_dir, "systems.tsv"))
write_tsv(expression_out, paste0(output_dir, "expression.tsv"))

message("\nsystems.tsv: ", nrow(systems), " systems, ", n_distinct(systems$strain), " strains")
systems %>% count(type, sort = TRUE) %>% print(n = 60)
message("\nexpression.tsv: ", nrow(expression_out), " rows, ", n_distinct(expression_out$run_id), " runs")
expression_out %>% summarize(units = n_distinct(tu_label), .by = system_id) %>% count(units, name = "systems") %>% print()
