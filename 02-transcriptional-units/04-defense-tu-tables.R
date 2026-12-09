# The goal of this script is to place the defense systems on the TU map, to support the claim that antiphage systems
# are complex but cohesive transcriptional units. One sheet per table is written to
# 02-transcriptional-units/E.COLI-DEFENSE-TUS.xlsx, read by 05-defense-tu-correlations.R, 06-figure-2hi-defense-tu-correlations.R and
# 07-suppl-figure-2ab-defense-tus.R.
#
# For every multi-gene defense system (curated defense genes, as in the main analyses):
#   - is it a full TU (all its genes in one TU), and if not, why (genes on both strands, an opposite-strand gene inserted
#     between them, or a same-strand split)
#   - which other genes share its TU(s): genes of another defense system, or non-defense genes (candidates)
#   - translation (OSTIR TIR percentile, all CDS) and promoter strength (TU-leading genes) relative to the genome
#
# Sheets:
#   systems      : one row per defense system (multi_gene flags the ones analysed)
#   genes        : one row per gene on a defense TU (defense genes and the genes sharing their TUs)
#   candidates   : non-defense genes on the TU of a multi-gene system (subset of genes, with product)
#   island_genes : genes of the defense islands (leading / embedded / defense / trailing) with their TU
#   tus          : one row per TU (all strains): promoter strength and TIR of the leading gene, observed expression
#                  (median CLR across runs), and whether it carries defense genes
#   strains      : strains included and what was available for each

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

results_dir = tu_results_dir   # 00-utilities: the server steps' results (NAS)
tus_table = paste0(results_dir, "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")   # 01-run-opdetect.py
transcripto_table = picardt_runs_table

defense_tus_file = paste0(tables_dir, "E.COLI-DEFENSE-TUS.xlsx")   # output: one sheet per table

bakta_cds = function(gff_path){
  # CDS of a Bakta GFF3 (Chr, Start, End, Strand, Geneid, gene_name, product)
  lines = readLines(gff_path, warn = FALSE)
  fasta = which(str_starts(lines, "##FASTA"))
  if (length(fasta) > 0) lines = lines[seq_len(fasta[1] - 1)]
  tibble(line = lines) %>%
    filter(!str_starts(line, "#"), str_count(line, "\t") == 8) %>%
    separate(line, into = c("Chr", "source", "feature", "Start", "End", "score", "Strand", "frame", "attributes"), sep = "\t") %>%
    filter(feature == "CDS") %>%
    transmute(Chr, Start = as.integer(Start), End = as.integer(End), Strand,
              Geneid = str_match(attributes, "locus_tag=([^;]+)")[, 2],
              gene_name = replace_na(str_match(attributes, "(?:^|;)gene=([^;]+)")[, 2], ""),
              product = str_replace_all(replace_na(str_match(attributes, "product=([^;]+)")[, 2], ""), c("%2C" = ",", "%3B" = ";")))
}

genome_percentile = function(x) round(rank(x, na.last = "keep", ties.method = "average") / sum(!is.na(x)) * 100, 1)   # 100 = strongest

classify = function(n_strands, n_tus, n_unmapped, interrupted){
  # TU structure of a multi-gene system. Splits imposed by the gene architecture (genes on both strands, or an
  # opposite-strand gene such as an IS inserted between them) are kept apart from same-strand splits, which are the
  # transcriptional ones
  case_when(n_unmapped > 0 ~ "not on TU map",
            n_tus == 1 ~ "single TU",
            n_strands > 1 ~ "split (both strands)",
            interrupted ~ "split (opposite-strand insertion)",
            .default = "split (same strand)")
}

# Load input data -----

tus = read_tsv(tus_table, show_col_types = FALSE)
defense = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>% mutate(defense_genes_count = as.integer(defense_genes_count))
islands = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defense islands", col_types = "c")
assertthat::assert_that(!any(duplicated(defense$Geneid)), msg = "Well, some genes are in several defense systems")

# Observed expression: median CLR of each gene across the runs of its strain (locus tags are strain specific)
expression = read_tsv(transcripto_table, col_select = c(Geneid, clr), show_col_types = FALSE) %>%
  group_by(Geneid) %>% summarize(median_clr = median(clr))

# Gene -> TU, with position in transcription order
gene_tu = tus %>%
  transmute(tu_id, Geneid = str_split(genes, ",")) %>%
  unnest(Geneid) %>%
  group_by(tu_id) %>% mutate(tu_position = row_number(), tu_n_genes = n()) %>% ungroup()

strains = sort(unique(defense$reference))
cds = map_dfr(strains, function(s){
  gff = file.path(genome_dir, s, paste0(s, "-bakta"), paste0(s, ".gff3"))
  assertthat::assert_that(file.exists(gff), msg = paste("Well, no annotation for", s))
  bakta_cds(gff) %>% mutate(reference = s)
})

# systems tab -----

systems = defense %>%
  group_by(reference, sys_id = defense_system, type = defense_type, subtype = defense_subtype) %>%
  group_modify(function(tmp, key){
    info = cds %>% filter(Geneid %in% tmp$Geneid)
    assertthat::assert_that(nrow(info) == nrow(tmp), msg = paste("Well,", key$sys_id, "has genes missing from the annotation"))
    sys_tus = sort(unique(gene_tu$tu_id[gene_tu$Geneid %in% tmp$Geneid]))
    others = setdiff(gene_tu$Geneid[gene_tu$tu_id %in% sys_tus], tmp$Geneid)
    # opposite-strand genes between the first and last gene of the system
    between = cds %>% filter(reference == key$reference, Chr == info$Chr[1], Start > min(info$Start), End < max(info$End), !Geneid %in% tmp$Geneid)
    n_strands = n_distinct(info$Strand)
    tibble(n_genes = nrow(tmp), multi_gene = nrow(tmp) > 1, n_strands = n_strands, n_tus = length(sys_tus),
           tu_structure = if (nrow(tmp) > 1) classify(n_strands, length(sys_tus), sum(!tmp$Geneid %in% gene_tu$Geneid), any(between$Strand != info$Strand[1])) else "single gene",
           n_genes_between = nrow(between),
           tu_ids = paste(sys_tus, collapse = ","),
           n_other_defense_genes_on_tus = sum(others %in% defense$Geneid),
           n_non_defense_genes_on_tus = sum(!others %in% defense$Geneid),
           other_systems_on_tus = paste(sort(unique(defense$defense_system[defense$Geneid %in% others])), collapse = ","))
  }) %>%
  ungroup()

# genes tab: genes on defense TUs -----

scores = map_dfr(strains, function(s){
  f = paste0(results_dir, s, "-RBS-PROMOTER-SCORES.tsv.gz")   # 03-score-rbs-promoters.py
  if (!file.exists(f)) return(tibble())
  read_tsv(f, show_col_types = FALSE) %>%
    mutate(promoter_tx_percentile = genome_percentile(promoter_tx_rate)) %>%
    select(Geneid, ostir_tir, ostir_tir_percentile, promoter_tx_rate, promoter_tx_percentile, promoter_tss_to_start)
})

genes = gene_tu %>%
  filter(tu_id %in% gene_tu$tu_id[gene_tu$Geneid %in% defense$Geneid]) %>%
  left_join(defense %>% select(Geneid, sys_id = defense_system, defense_annotation), by = "Geneid") %>%
  group_by(tu_id) %>%
  mutate(tu_systems = paste(sort(unique(na.omit(sys_id))), collapse = ","),
         first_defense = min(tu_position[!is.na(sys_id)]), last_defense = max(tu_position[!is.na(sys_id)])) %>%
  ungroup() %>%
  mutate(relative_to_defense_genes = case_when(!is.na(sys_id) ~ NA_character_, tu_position < first_defense ~ "upstream",
                                               tu_position > last_defense ~ "downstream", .default = "internal"),
         defense_gene = !is.na(sys_id)) %>%
  left_join(cds %>% select(reference, Geneid, Chr, Start, End, Strand, gene_name, product), by = "Geneid") %>%
  left_join(scores, by = "Geneid") %>%
  left_join(expression, by = "Geneid") %>%
  select(reference, tu_id, tu_n_genes, tu_position, Geneid, sys_id, tu_systems, relative_to_defense_genes, Chr, Start, End, Strand,
         gene_name, product, defense_annotation, ostir_tir, ostir_tir_percentile, promoter_tx_rate, promoter_tx_percentile,
         promoter_tss_to_start, median_clr, defense_gene) %>%
  arrange(reference, tu_id, tu_position)
assertthat::assert_that(!any(duplicated(genes$Geneid)), msg = "Well, the joins duplicated genes")

multi = systems$sys_id[systems$multi_gene]
candidates = genes %>%
  filter(is.na(sys_id), map_lgl(str_split(tu_systems, ","), ~ any(.x %in% multi))) %>%
  select(reference, tu_id, tu_systems, tu_position, tu_n_genes, relative_to_defense_genes, Geneid, gene_name, product, ostir_tir_percentile, median_clr)

# island_genes tab: island genes with their TU (CDS on the TU map only) -----

island_genes = islands %>%
  select(reference, island_name, Geneid, Strand, gene_type, defense_system, Product) %>%
  left_join(gene_tu %>% select(Geneid, tu_id), by = "Geneid") %>%
  left_join(expression, by = "Geneid")

# tus tab: promoter strength and TIR of the leading gene vs observed expression -----

tus_out = tus %>%
  select(reference, tu_id, n_genes, leading_gene, genes) %>%
  mutate(defense_tu = map_lgl(str_split(genes, ","), ~ any(.x %in% defense$Geneid))) %>%
  left_join(scores %>% rename(leading_gene = Geneid), by = "leading_gene") %>%
  left_join(expression %>% rename(leading_gene = Geneid, leading_median_clr = median_clr), by = "leading_gene") %>%
  select(-genes)

strains_table = defense %>%
  group_by(reference) %>%
  summarize(n_systems = n_distinct(defense_system), n_multi_gene = n_distinct(defense_system[defense_genes_count > 1])) %>%
  mutate(scores = file.exists(paste0(results_dir, reference, "-RBS-PROMOTER-SCORES.tsv.gz")))

strains_table
systems %>% filter(multi_gene) %>% count(tu_structure, sort = TRUE)
candidates %>% count(relative_to_defense_genes)

# Write the tables -----

tables = list(systems = systems, genes = genes, candidates = candidates, island_genes = island_genes, tus = tus_out, strains = strains_table)
dir.create(dirname(defense_tus_file), showWarnings = FALSE)
writexl::write_xlsx(tables, defense_tus_file)   # one sheet per table
