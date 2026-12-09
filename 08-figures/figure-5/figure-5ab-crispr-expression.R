# The goal of this script is to draw the expression panels of Figure 5, from Picard-T-figures/suppl-figure-9-CRISPR-
# expression.R of the paper repository:
#   a. how highly the CRISPR-Cas genes are expressed in each strain that encodes one, as their rank among all the genes
#      of that strain (top %, 0 being the most expressed)
#   b. the expression of every gene of the locus in the two strains the interference assays compare, each in the medium
#      it is tested in. Drawn as two plots against the same coordinate, the points and the gene track under them.
#      A locus carried on the minus strand is mirrored, so that every track reads in the direction it is transcribed,
#      as a CRISPR-Cas locus is drawn: cas3, the cascade genes, then cas1 and cas2.
# Suppl. Figure 14 is the locus of both of those strains, in the two media their assays are run in (LB 37 C and
# LB 20 C, both phases), with the gene track of each strain under it.
#
# The two strains and their media are the comparison of Figure 5, and are named below.
#
# Inputs: the run- and condition-level CLR (01-picardt-correlations.R), the curated defense genes (suppl_table_1_ss,
# tab "E. coli") and the Bakta CDS of the strain genomes (genome_dir)
# Outputs (08-figures/):
#   panels-figure-5ab.rds : rank (5a), points and genes (5b), locus_detail and the two tracks locus_track and
#     locus_track_other (Suppl. Figure 14)
#   main-05ab-crispr-expression.xlsx : the rank of the CRISPR-Cas genes per strain and condition (rank), both loci gene by gene
#     (locus), the CLR of every run of panel b (expression) and of both strains in every condition (conditions)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

counts_file = paste0(tables_dir, "main-05ab-crispr-expression.xlsx")   # output: one sheet per table


# The comparison of Figure 5: each strain in the medium its interference assay is run in (08-figures/figure-5c)
# The medium is its code in the run names (medium_dict, 00-utilities), so that the label is built once, here
example_strains = tribble(~reference,  ~medium_code,
                          "ECOR-46",   "M2",            # LB 20 C
                          "BW25113",   "M1") %>%        # LB 37 C
  mutate(colour = unname(example_strain_colors[reference]),   # 00-utilities, shared with Figure 5C
         label = paste0(reference, " (", medium_dict[medium_code], ")"))
example_colors = setNames(example_strains$colour, example_strains$label)   # the two colours of the figure

# The two conditions of Suppl. Figure 14, the media of the interference assays in the exponential phase. Warm for
# 37 C and cool for 20 C, so that the colour carries the variable, and neither is a colour of example_strain_colors:
# Figure 5B spends those two on the strains, and this panel draws both strains in both media
condition_colors = c("LB 37°C" = "#B4654A", "LB 20°C" = "#3F7CAC")

# The colours of panel a, one per strain, as the figure draws them; any other strain falls back on grey
crispr_strain_colors = c("NILS04" = "#FDB8C1", "BE" = "#1E5C62", "ECOR-49" = "#F59F75", "BW25113" = "#48714E",
                         "BDX03" = "#0F3C5F", "ECOR-44" = "#818231", "ECOR-46" = "#C29037")

# Load input data -----

defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, Geneid, defense_system, defense_type, defense_subtype, defense_annotation)
crispr = defenses %>% filter(is_crispr_cas(defense_type))   # 00-utilities: the sheet names the type Cas
assertthat::assert_that(nrow(crispr) > 0,
                        msg = paste0("Well, the curated defense genes hold no CRISPR-Cas system. The types in the ",
                                     "sheet are: ", paste(sort(unique(defenses$defense_type)), collapse = ", ")))
message(sprintf("%d CRISPR-Cas genes, %d systems, %d strains", nrow(crispr), n_distinct(crispr$defense_system),
                n_distinct(crispr$reference)))

condition_clr = picardt_expression("conditions")   # 00-utilities/expression.R
run_clr = picardt_expression("runs")

# Panel a: how highly the locus is expressed in each strain -----

# The strains the panel draws: the ones carrying the subtype the Results name, which is what the published panel
# shows. The collection also carries two type I-F systems (381A, IAI46); drawn with the others they came out grey,
# having no colour of their own, and the panel then had nine strains where the paper describes seven.
subtype_shown = "I-E"
crispr_shown = crispr %>% filter(str_detect(defense_subtype, fixed(subtype_shown)))
assertthat::assert_that(nrow(crispr_shown) > 0,
                        msg = paste0("Well, no CRISPR-Cas gene is of subtype ", subtype_shown, ". The subtypes in the ",
                                     "sheet are: ", paste(sort(unique(crispr$defense_subtype)), collapse = ", ")))
message(sprintf("panel a: %d of %d strains carry a subtype %s system; the others (%s) are not drawn",
                n_distinct(crispr_shown$reference), n_distinct(crispr$reference), subtype_shown,
                paste(setdiff(crispr$reference, crispr_shown$reference), collapse = ", ")))

# The rank of every gene among the genes of its strain, in each condition: one point per gene and condition, so the
# box is the spread over both. It was the rank of each gene's median CLR instead, which gives one point per gene,
# which is why the panel came out tight with outliers where the paper has wide boxes and long whiskers, and why the
# four strains whose medians sit within five points of each other had changed places. Figure 2A ranks the same way.
crispr_rank = condition_rank() %>% inner_join(crispr_shown, by = c("reference", "Geneid"))   # 00-utilities/expression.R
crispr_rank %>% group_by(reference) %>%
  summarize(genes = n_distinct(Geneid), conditions = n_distinct(condition), median_top = median(top_percent)) %>%
  arrange(median_top) %>% print(n = 20)

panel_rank = crispr_rank %>%
  mutate(strain = fct_reorder(reference, top_percent, .fun = median)) %>%   # the most expressed at the bottom, as the figure
  ggplot(aes(x = top_percent, y = strain, colour = reference)) +
  geom_boxplot(aes(fill = after_scale(alpha(colour, 0.25))), linewidth = 0.3, outlier.size = 0.4) +
  scale_x_reverse(limits = c(100, 0)) +   # the most expressed genes to the right, as the figure
  scale_colour_manual(values = crispr_strain_colors, na.value = "grey60") +
  xlab("Ranked expression (top %)") +
  theme_minimal() +
  theme(legend.position = "none", axis.title.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(), text = element_text(size = 6))
panel_rank

# Panel b: the locus gene by gene, in the two strains of the interference assays -----

# The genes of the locus strain, with their coordinates: they give the x of both plots, so that the points sit above
# their gene. The other strain's genes are placed on the gene of the same name.
# Named here, and not taken as example_strains$reference[[1]]: that tribble is ordered for the colour legend, so the
# locus followed whichever strain happened to be listed first, which was not the one the figure draws.
locus_reference = "BW25113"
assertthat::assert_that(locus_reference %in% example_strains$reference,
                        msg = paste("Well,", locus_reference, "is not one of the strains this figure draws:",
                                    paste(example_strains$reference, collapse = ", ")))
# start, end and strand stay the genome's, and are what the locus sheet carries. drawn_start, drawn_end and
# drawn_strand are the same locus laid out for the figure, and x is the coordinate the points of panel b sit on.
strain_locus = function(reference_name){
  locus = crispr %>%
    filter(reference == reference_name) %>%
    left_join(read_bakta_cds(paste0(genome_dir, reference_name, "/", reference_name, "-bakta/", reference_name, ".gff3")) %>%
                transmute(Geneid, contig = Chr, start = Start, end = End, strand = Strand), by = "Geneid") %>%
    filter(!is.na(start)) %>%
    mutate(gene = gene_label(coalesce(defense_annotation, Geneid)))   # 00-utilities/figure-helpers.R
  assertthat::assert_that(!any(duplicated(locus$gene)),
                          msg = paste("Well, two genes of the", reference_name,
                                      "locus carry one label once the DefenseFinder index is stripped:",
                                      paste(unique(locus$gene[duplicated(locus$gene)]), collapse = ", ")))
  # mirror_if_minus (orient_locus, 00-utilities): a locus whose genes are mostly on the minus strand is turned, so
  # that it is drawn in the direction it is transcribed, as a CRISPR-Cas locus is drawn - cas3, the cascade genes,
  # then cas1 and cas2. The two strains of Figure 5 carry theirs in opposite orientations, BW25113 on the minus
  # strand and ECOR-46 on the plus, so without it one of the two reads backwards and the two cannot be read against
  # each other. The mirror turns the gene track and the points of panel b at once, both being on these coordinates.
  # Figures 3A and 4C do not ask for it: their loci have no such convention.
  message("the ", reference_name, " locus:")
  orient_locus(locus, mirror_if_minus = TRUE)
}

other_reference = setdiff(example_strains$reference, locus_reference)   # the second strain, drawn in Suppl. Figure 14
assertthat::assert_that(length(other_reference) == 1,
                        msg = paste("Well, Figure 5B compares two strains, and this one lists",
                                    nrow(example_strains), ":", paste(example_strains$reference, collapse = ", ")))

loci = set_names(c(locus_reference, other_reference)) %>% map(strain_locus)
walk2(loci, names(loci), function(locus, reference_name){
  assertthat::assert_that(nrow(locus) > 0, msg = paste("Well, no CRISPR-Cas gene of", reference_name, "is in the Bakta CDS"))
  locus %>% select(gene, contig, start, end, strand, drawn_start) %>% print(n = 30)
})
locus_genes = loci[[locus_reference]]   # panel b places both strains on this one

# Every run of the two strains in its medium, in the phase the published panel draws, placed on the gene of that
# name in the example strain. Exponential only, as suppl-figure-9-CRISPR-expression.R of the paper repository
# (growth == "Expo"): drawn across both phases this panel had twice the points of the one in the manuscript.
locus_phase = "Expo"
locus_expression = run_clr %>%
  filter(phase == locus_phase) %>%
  mutate(medium_code = str_extract(condition, "M[0-9]+")) %>%
  inner_join(example_strains, by = c("reference", "medium_code")) %>%
  inner_join(defenses %>% transmute(reference, Geneid, gene = gene_label(defense_annotation)), by = c("reference", "Geneid")) %>%
  inner_join(locus_genes %>% select(gene, x), by = "gene") %>%
  mutate(label = factor(label, levels = example_strains$label))
assertthat::assert_that(nrow(locus_expression) > 0,
                        msg = paste("Well, no", locus_phase,
                                    "run of the two strains of Figure 5 is in the medium it is compared in"))
message(sprintf("panel b: %d points, %d genes, %d runs", nrow(locus_expression), n_distinct(locus_expression$x),
                n_distinct(locus_expression$sample)))

# What panel b cannot draw, named rather than dropped in silence: a gene of the second strain that the strain the
# panel is drawn on does not carry, and a gene of either locus that has no expression at all. Both were silent, and
# that is how ECOR-46's cse2 went missing from the panel without anything saying so.
unplaced = loci[[other_reference]] %>% anti_join(locus_genes, by = "gene")
if (nrow(unplaced) > 0)
  message("panel b: ", nrow(unplaced), " gene(s) of ", other_reference, " have no gene of that name in ",
          locus_reference, ", so they are not drawn: ", paste(unplaced$gene, collapse = ", "))
no_expression = bind_rows(loci) %>% anti_join(run_clr %>% distinct(reference, Geneid), by = c("reference", "Geneid"))
if (nrow(no_expression) > 0)
  message("panel b: ", nrow(no_expression), " gene(s) of the two loci have no expression in any run: ",
          paste(no_expression$reference, no_expression$gene, collapse = ", "))

panel_points = locus_expression %>%
  ggplot() +
  geom_point(aes(x = x, y = clr, colour = label), size = 0.6) +
  scale_colour_manual(values = example_colors) +
  ylab("Expression levels\n(Centered Log2-ratios)") +
  guides(colour = guide_legend(title = NULL, ncol = 1)) +
  theme_minimal() +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),   # the gene track below carries the coordinate
        legend.position = c(0.75, 0.75), legend.key.size = unit(2, "mm"),   # the legend sits inside the panel, as the figure
        panel.grid.minor = element_blank(), text = element_text(size = 6))
panel_points

# The gene track under the points, drawn on the same coordinate (gene_arrow: 00-utilities). A function, because
# Suppl. Figure 14 draws the track of both strains: each on its own coordinate, since the two loci sit at different
# positions of different genomes
gene_track = function(locus, title = NULL)   # gene_track_layers: 00-utilities/figure-helpers.R, with Figures 3A and 4C
  ggplot() +
    gene_track_layers(locus) +
    labs(title = title) +
    theme_void() +
    theme(legend.position = "none", plot.title = element_text(size = 6), text = element_text(size = 6))

panel_genes = gene_track(locus_genes)
panel_genes

# Suppl. Figure 14: the locus of both strains, gene by gene, in the media the assays are run in -----

# The x of the panel: the locus in the order it is transcribed, which both strain_locus() calls have laid out the
# same way, with any gene the second strain alone carries after it. Both rows are drawn on these levels
# (drop = FALSE below), so that the two strains line up gene by gene and the tracks below are read across them.
extra_genes = setdiff(loci[[other_reference]]$gene, loci[[locus_reference]]$gene)
if (length(extra_genes) > 0)
  message("Suppl. Figure 14: ", length(extra_genes), " gene(s) of ", other_reference, " are not in the ",
          locus_reference, " locus and are placed after it: ", paste(extra_genes, collapse = ", "))
gene_levels = c(loci[[locus_reference]]$gene, extra_genes)

# Every run of the two strains, on the genes of its own locus: the table of the panel, and the sheet the report
# recomputes the claim from, so every medium is kept here and the panel below draws the two of the assays
locus_conditions = run_clr %>%
  filter(reference %in% names(loci)) %>%
  inner_join(bind_rows(loci) %>% select(reference, Geneid, gene), by = c("reference", "Geneid")) %>%
  mutate(medium = run_medium(condition), gene = factor(gene, levels = gene_levels),
         reference = factor(reference, levels = names(loci)))

# Only the media the interference assays are run in (08-figures/figure-5/figure-5c), LB 37 C and LB 20 C, and only
# the exponential phase, which is the phase panel b draws (locus_phase). The four other media and the overnight runs
# are dropped, so that the panel reads beside panel b and beside the assays it is shown with.
assay_media = unname(medium_dict[example_strains$medium_code])
locus_drawn = locus_conditions %>%
  mutate(medium = factor(medium, levels = assay_media)) %>%
  filter(!is.na(medium), phase == locus_phase) %>%   # the phase panel b draws, so the two read together
  arrange(medium) %>%
  mutate(condition_label = fct_inorder(as.character(medium)))
assertthat::assert_that(all(levels(locus_drawn$condition_label) %in% names(condition_colors)),
                        msg = paste("Well, Suppl. Figure 14 draws conditions no colour is set for:",
                                    paste(setdiff(levels(locus_drawn$condition_label), names(condition_colors)),
                                          collapse = ", ")))
message(sprintf("Suppl. Figure 14 (%s): %d points, %d genes, %d conditions, %s", locus_phase, nrow(locus_drawn),
                n_distinct(locus_drawn$gene), n_distinct(locus_drawn$condition_label),
                paste(levels(locus_drawn$reference), collapse = " and ")))

locus_detail = locus_drawn %>%
  ggplot(aes(x = gene, y = clr, colour = condition_label)) +
  geom_boxplot(aes(fill = after_scale(alpha(colour, 0.2))), linewidth = 0.3, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0, dodge.width = 0.75), size = 0.4) +
  scale_x_discrete(drop = FALSE) +   # the same genes on both rows, so that the two strains line up
  scale_colour_manual(values = condition_colors) +
  facet_grid(reference ~ ., switch = "y") +   # the strain beside the condition, in the one panel
  ylab("Expression levels (centered log2)") +
  guides(colour = guide_legend(title = NULL, ncol = 1)) +
  theme_minimal() +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.key.size = unit(2, "mm"), panel.grid.minor = element_blank(),
        strip.placement = "outside", text = element_text(size = 6))
locus_detail

# A track per strain, each on its own genomic coordinate: the gene order of the panel above is read off them
locus_track = gene_track(loci[[locus_reference]], title = locus_reference)
locus_track_other = gene_track(loci[[other_reference]], title = other_reference)
locus_track_other

# Save the panels for 00-utilities/figure-panels.R (A and B of Figure 5, and Suppl. Figure 14) -----

saveRDS(list(rank = panel_rank, points = panel_points, genes = panel_genes,
             locus_detail = locus_detail, locus_track = locus_track, locus_track_other = locus_track_other),
        paste0(panels_dir, "panels-figure-5ab.rds"))

# Write the tables -----

write_result_tables(list(rank = crispr_rank %>% transmute(reference, Geneid, gene = defense_annotation, defense_system,
                                                          condition, clr, top_percent) %>%
                           arrange(reference, top_percent, gene),
                         locus = bind_rows(loci) %>%
                           select(reference, Geneid, gene, contig, start, end, strand, defense_system) %>%
                           arrange(reference, start),
                         # the points of panel b and of Suppl. Figure 14: the CLR of every run, so that the expression
                         # the two strains are compared at can be recomputed (00-utilities/print-statistics.R)
                         expression = locus_expression %>%
                           transmute(reference, label, Geneid, gene, sample, condition, phase, clr) %>%
                           arrange(label, gene, sample),
                         conditions = locus_conditions %>%
                           transmute(reference, Geneid, gene, medium, phase, sample, clr) %>%
                           arrange(reference, gene, medium, phase, sample)),
                    counts_file)   # 00-utilities: one sheet per table

# Suppl. Figure 14 draws the locus of both strains condition by condition. Its rows are the gene track and the
# per-condition CLR above, kept here as well so that the figure has a table of its own.
write_result_tables(list(locus = bind_rows(loci) %>%
                           select(reference, Geneid, gene, contig, start, end, strand, defense_system) %>%
                           arrange(reference, start),
                         conditions = locus_conditions %>%
                           transmute(reference, Geneid, gene, medium, phase, sample, clr) %>%
                           arrange(reference, gene, medium, phase, sample)),
                    paste0(tables_dir, "suppl-14-crispr-locus.xlsx"))
