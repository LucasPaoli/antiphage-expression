# The goal of this script is to consolidate the correlations between defense systems and mobile genetic elements of the
# paper (Figure 3k prophages, Figure 3l transposases, Suppl. Figure 7 plasmids) on the revised co-expression, as a
# self-standing supplementary figure. Storyline (00-utilities/utilities.R, coupling_tests):
#   - signal: Picard-T across conditions (replicate runs averaged), raw correlations
#   - explanation: the same after removing AT richness (mobile elements are AT-rich)
#   - controls: E. coli K-12 compendium (PRECISE-1K, more samples), and the other iModulons species (generality)
# Each element is summarised by the median CLR of its marker genes (non-defense genes only), as in the paper:
#   - prophages    : geNomad proviruses, structural genes (tail, head, capsid in the Bakta / NCBI product or the
#                    geNomad annotation; Figure 3k)
#   - transposases : genes annotated as transposases, one set per product (IS family; Figure 3l)
#   - plasmids     : geNomad plasmids, conjugation genes (CONJscan annotation; Suppl. Figure 7 of the preprint)
# A defense system is the median CLR of its genes; the background is the non-defense genes outside the element. Each
# system is flagged when it lies in the element (prophage region or plasmid contig): a system carried by an element
# shares its copy number and induction.
#
# Prophage and plasmid genes are the CDS of the annotation (Bakta for Picard-T, the iModulons GFF table otherwise) that
# lie in the provirus coordinates (from the geNomad provirus name) or on the plasmid contig; geNomad gene annotations
# are matched to them by contig, strand and stop coordinate (prodigal-gv and the annotation may differ in start codon).
#
# Output: 05-marker-vignettes/mge/suppl-09-mge.xlsx, one sheet per table, read by figure-mge.R
#   mge_elements : elements per genome (class, contig, coordinates, marker genes and all genes found in the expression)
#   mge          : per defense system, element and adjustment, r and percentiles (abs, signed, GC-matched), and whether
#                  the system lies in the element
#   mge_control  : r of non-defense genes with the elements, subsampled for display (n_control_display per genome and
#                  element class, as the violins pool the elements of a class; tests use all genes)
#   mge_expression : expression of the Picard-T prophages and plasmids (Suppl. Figure 8 of the paper): median CLR of the
#                  marker genes of each element in each condition (display_samples)
#   mge_examples : per element class (prophage, transposase), one system outside the element against it, condition means
#                  +/- SD of the runs (00-utilities vignette_example)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

mge_file = paste0(tables_dir, "suppl-09-mge.xlsx")   # output: one sheet per table

structural_pattern = "[T|t]ail|[H|h]ead|[C|c]apsid"   # prophage structural genes, as in Figure 3k
transposase_pattern = "[T|t]ransposase"               # as in Figure 3l
mge_examples = list(   # the examples of the paper (Figure 3k, 3l); NULL: the system with the highest |r|; marker NA: its element with the highest |r|
  prophage = c(genome = "ECOR-46", defense_system = "ECOR-46-contig_2_BREX_I_3", marker = "prophage | contig_2|provirus_3671432_3707551"),
  transposase = c(genome = "BW25113", defense_system = "BW25113-contig_1_Hachiman_1", marker = NA))   # IS30 in the paper
set.seed(1)

read_bakta_tsv = function(path){
  # CDS of a Bakta table: contig, start, end, strand, locus tag, product (comment lines "# ", header "#Sequence Id")
  lines = readLines(path, warn = FALSE)
  header = which(str_starts(lines, "#Sequence Id"))[1]
  read_tsv(I(lines[header:length(lines)]), col_types = cols(.default = "c"), quote = "") %>%
    rename(contig = 1) %>%
    filter(Type == "cds") %>%
    transmute(contig, start = as.numeric(Start), end = as.numeric(Stop), strand = Strand, Geneid = `Locus Tag`, product = Product)
}

element_genes = function(cds, genomad){
  # Elements of a genome (geNomad proviruses and plasmid contigs, read by read_genomad of 00-utilities, shared with
  # 04-imodulons): all CDS in each prophage region or plasmid contig, with the marker genes (structural genes,
  # conjugation genes), and the transposase sets
  cds = cds %>% mutate(stop = ifelse(strand == "+", end, start))
  regions = genomad %>% distinct(element_class, element, contig, element_start, element_end)
  in_elements = bind_rows(
    regions %>% filter(element_class == "prophage") %>%
      inner_join(cds, by = "contig", relationship = "many-to-many") %>% filter(start >= element_start, end <= element_end),
    regions %>% filter(element_class == "plasmid") %>% inner_join(cds, by = "contig", relationship = "many-to-many")) %>%
    left_join(genomad %>% select(element, contig, strand, stop, annotation_conjscan, annotation_description), by = c("element", "contig", "strand", "stop")) %>%
    mutate(marker_flag = case_when(element_class == "prophage" ~ grepl(structural_pattern, product) | grepl(structural_pattern, annotation_description),
                                   element_class == "plasmid" ~ !is.na(annotation_conjscan) & annotation_conjscan != ""))
  transposases = cds %>% filter(grepl(transposase_pattern, product)) %>%
    transmute(element_class = "transposase", element = product, Geneid, marker_flag = TRUE)
  bind_rows(in_elements %>% select(element_class, element, contig, element_start, element_end, Geneid, marker_flag), transposases)
}

# Load input data -----

inputs = load_vignette_inputs()
strains = sort(unique(inputs$genes$genome[inputs$genes$dataset == "Picard-T"]))
imodulons_cds = read_tsv(gff_table, show_col_types = FALSE) %>%
  filter(!is.na(im_gene_id)) %>%
  transmute(genome = reference, contig = seqid, start, end, strand, Geneid = im_gene_id, product = gene_product)

# Elements, genome by genome -----

elements = list()
for (s in strains){
  elements[[length(elements) + 1]] = element_genes(read_bakta_tsv(paste0(genome_dir, s, "/", s, "-bakta/", s, ".tsv")),
                                                   read_genomad(paste0(genome_dir, s, "/", s, "-genomad/", s, "_summary/"), s)) %>%
    mutate(dataset = "Picard-T", genome = s, .before = 1)
}
for (s in intersect(names(imodulons_genomes_dict), unique(imodulons_cds$genome))){
  assembly = imodulons_genomes_dict[[s]]
  genomad_dir = paste0(imodulons_genome_dir, s, "/", assembly, "/", assembly, "-genomad/", assembly, "_summary/")
  # read_genomad returns nothing when the files are not there, which is also what it returns when geNomad found
  # nothing, so a genome whose run never happened contributed no element to this table and said nothing about it.
  # E. coli is the one with no run, on the assembly imodulons_genomes_dict names (deposit/README.md), so this fires for it
  if (!dir.exists(genomad_dir))
    message(sprintf("%s (%s): no geNomad folder at %s, so this genome contributes no prophage and no plasmid gene",
                    s, assembly, genomad_dir))
  genomad = read_genomad(genomad_dir, assembly)
  genome_cds = imodulons_cds %>% filter(genome == s) %>% select(-genome)
  if (nrow(genomad) > 0 && !any(genomad$contig %in% genome_cds$contig)) warning(sprintf("%s: geNomad contigs do not match the GFF seqids", s))
  elements[[length(elements) + 1]] = element_genes(genome_cds, genomad) %>% mutate(dataset = "iModulons", genome = s, .before = 1)
}
elements = bind_rows(elements)

# Correlations, genome by genome -----

elements = elements %>% mutate(marker = paste(element_class, element, sep = " | "), is_marker = marker_flag) %>% select(-marker_flag)
mge = marker_vignette(inputs,
                      markers = elements %>% filter(is_marker) %>% transmute(dataset, genome, Geneid, gene_name = NA_character_, marker),
                      min_markers = 1, summary = "profile",
                      exclude = elements %>% select(dataset, genome, marker, Geneid))   # background: genes outside the element

# Systems in the element they are compared with (prophage region, plasmid contig)
in_element = inputs$defenses %>% select(dataset, genome, defense_system, Geneid) %>%
  inner_join(elements %>% filter(element_class != "transposase") %>% distinct(dataset, genome, marker, Geneid), by = c("dataset", "genome", "Geneid"), relationship = "many-to-many") %>%
  distinct(dataset, genome, marker, defense_system) %>% mutate(system_in_element = TRUE)
mge_systems = mge$systems %>%
  left_join(in_element, by = c("dataset", "genome", "marker", "defense_system")) %>%
  separate(marker, into = c("element_class", "element"), sep = " \\| ", extra = "merge") %>%
  mutate(system_in_element = case_when(element_class == "transposase" ~ NA, TRUE ~ replace_na(system_in_element, FALSE)))
mge_control = mge$control %>% separate(marker, into = c("element_class", "element"), sep = " \\| ", extra = "merge") %>%
  group_by(dataset, genome, samples, centring, method, adjustment, element_class) %>%   # the violins pool the elements of a class:
  slice_sample(n = n_control_display) %>% ungroup()                                     # n_control_display genes per class, not per element
mge_elements = elements %>%
  semi_join(inputs$genes, by = c("dataset", "genome", "Geneid")) %>%
  group_by(dataset, genome, element_class, element, contig, element_start, element_end) %>%
  summarize(n_genes = n(), n_marker_genes = sum(is_marker), .groups = "drop")

summarise_coupling(mge_systems %>% filter(!system_in_element %in% TRUE), samples, centring, method, dataset, element_class, adjustment) %>% print(n = 30, width = 250)

# Examples: a system outside the element, against the element (one per class)
outside = mge$systems %>% left_join(in_element, by = c("dataset", "genome", "marker", "defense_system")) %>% filter(!system_in_element %in% TRUE)
mge_example_values = imap_dfr(mge_examples, ~ vignette_example(inputs, outside %>% filter(str_starts(marker, paste0(.y, " \\| "))),
                                                             elements %>% filter(is_marker), .x) %>% mutate(element_class = .y, .before = 1))
mge_example_values %>% distinct(element_class, genome, defense_system, marker, n_marker_genes, corr_label) %>% print(width = 250)

# Expression of the elements (Suppl. Figure 8 of the paper): Picard-T prophages and plasmids, the median CLR of their
# marker genes in each condition
mge_expression = map_dfr(strains, function(s){
  mat = inputs$matrix(list(dataset = "Picard-T", genome = s, samples = display_samples, centring = "none"))
  el = elements %>% filter(dataset == "Picard-T", genome == s, element_class != "transposase", is_marker, Geneid %in% colnames(mat))
  if (nrow(el) == 0) return(tibble())
  m = profiles(mat, split(el$Geneid, el$marker)); rownames(m) = rownames(mat)
  as_tibble(m, rownames = "condition") %>% pivot_longer(-condition, names_to = "marker", values_to = "clr") %>%
    left_join(el %>% count(marker, name = "n_marker_genes"), by = "marker") %>% mutate(genome = s, .before = 1)
}) %>% separate(marker, into = c("element_class", "element"), sep = " \\| ", extra = "merge")
mge_expression %>% group_by(element_class) %>%
  summarize(n_elements = n_distinct(paste(genome, element)), median_clr = median(clr), max_clr = max(clr), .groups = "drop") %>% print()

# Write the tables -----

tables = list(mge_elements = mge_elements, mge = mge_systems, mge_control = mge_control, mge_expression = mge_expression,
              mge_examples = mge_example_values)
map_int(tables, nrow)
dir.create(dirname(mge_file), showWarnings = FALSE, recursive = TRUE)
write_result_tables(tables, mge_file)   # 00-utilities: tables of 1M+ rows as tsv.gz   # one sheet per table
