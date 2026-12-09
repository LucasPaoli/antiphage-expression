# The goal of this script is to draw the example panels of Figure 3, from Picard-T-figures/figure-3acdef-drivers.R and
# the volcano of figure-3bg-deseq2.R:
#   a. one R-M system gene by gene, in two media, with the gene track under it (drawn as two plots)
#   b. the volcano of every gene of that strain in the same contrast, the system's genes picked out
#   c-f. one defense system per driver - temperature, minimal medium, acid, growth phase - as the median expression of
#        its genes in each of the two conditions, with the log2 fold change and the adjusted p-value of the contrast
#
# Which system stands for which driver is the figure's choice, and is the table below. Each is compared with LB 37 C
# within one growth phase, except the last, which is overnight against exponential within one medium.
#
# Inputs: the run-level CLR (01-picardt-correlations.R), the DESeq2 contrasts of the paper (deseq2_table), the curated
# defense genes (suppl_table_1_ss, tab "Picard-T defenses") and the Bakta CDS of the strain genomes (genome_dir)
# Outputs (08-figures/):
#   panels-figure-3-examples.rds : rm_points and rm_genes (a), volcano (b), example_c to example_f
#   main-03abcdef-examples.xlsx : the expression behind every panel, and the contrast of each example

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

counts_file = paste0(tables_dir, "main-03abcdef-examples.xlsx")   # output: one sheet per table

# The examples of the figure. medium_code is the medium of the run names (medium_dict, 00-utilities); phase is the
# growth phase the two media are compared in, or NA to compare the two phases within that medium instead.
examples = tribble(
  ~panel, ~reference, ~defense_system,                     ~medium_code, ~phase, ~title,
  "a",    "NILS44",   "NILS44-contig_1_RM_Type_II_16",     "M4",         "ON",   "R-M type II in strain NILS44",
  "c",    "NILS08",   "NILS08-contig_1_Hna_4",             "M2",         "Expo", "Hna\nin strain NILS08",
  "d",    "ECOR-44",  "ECOR-44-contig_1_Zorya_TypeI_13",   "M7",         "ON",   "Zorya type I\nin strain ECOR-44",
  "e",    "IAI46",    "IAI46-contig_1_PD-T4-3_8",          "M5",         "Expo", "PD-T4-3\nin strain IAI46",
  "f",    "536",      "536-contig_1_Thoeris_II_5",         "M4",         NA,     "Thoeris type II\nin strain 536")

reference_medium_code = "M1"                                  # LB 37 C, the reference of every contrast
example_colors = c(reference = "#FAA588", treatment = "#185460")   # the two colours of the figure
clr_limits = c(-4, 4)                                         # the shared y axis of the example panels

# Load input data -----

defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, Geneid, defense_system, defense_type, defense_annotation)
run_clr = picardt_expression("runs") %>% mutate(medium_code = str_extract(condition, "M[0-9]+"))   # 00-utilities
assertthat::assert_that(!all(is.na(run_clr$medium_code)), msg = "Well, no condition name holds a medium code")

# Sanity check: every example is a system of the curated sheet
missing = setdiff(examples$defense_system, defenses$defense_system)
assertthat::assert_that(length(missing) == 0, msg = paste("Well, these systems are not in the curated sheet:", paste(missing, collapse = ", ")))

# The DESeq2 contrasts of the paper, oriented as Figure 3G: each medium against LB 37 C within a phase, and overnight
# against exponential within a medium (deseq2_orient, de_systems: 00-utilities/expression.R)
deseq2 = read_tsv(deseq2_table, show_col_types = FALSE) %>% deseq2_orient()
system_de = de_systems(deseq2 %>% select(reference, Geneid, log2fc, padj, comparison, medium), defenses, comparison, medium)

# The contrast of each example: its medium as the DESeq2 table names it, and the comparison of its phase
examples = examples %>%
  mutate(medium_label = unname(medium_dict[medium_code]),
         deseq2_medium = names(deseq2_medium_labels)[match(medium_label, deseq2_medium_labels)],
         comparison = case_when(is.na(phase) ~ "Overnight vs exponential", phase == "Expo" ~ "Exponential", .default = "Overnight"),
         deseq2_medium = if_else(is.na(phase), deseq2_medium, deseq2_medium)) %>%
  left_join(system_de %>% select(reference, defense_system, comparison, deseq2_medium = medium, log2fc, padj, n_genes),
            by = c("reference", "defense_system", "comparison", "deseq2_medium"))
assertthat::assert_that(!anyNA(examples$medium_label), msg = "Well, an example has a medium code that is not in medium_dict")
examples %>% select(panel, reference, defense_system, medium_label, comparison, n_genes, log2fc, padj) %>% print()

# The runs of each example: the median CLR of the system's genes in each of the two conditions -----

example_points = function(ex){
  genes = defenses %>% filter(reference == ex$reference, defense_system == ex$defense_system) %>% pull(Geneid)
  runs = run_clr %>% filter(reference == ex$reference, Geneid %in% genes)
  if (is.na(ex$phase)){   # the two growth phases of one medium
    runs %>% filter(medium_code == ex$medium_code) %>%
      mutate(group = if_else(phase == "Expo", "reference", "treatment"),
             group_label = phase)
  } else {                # the example medium against LB 37 C, within one phase
    runs %>% filter(phase == ex$phase, medium_code %in% c(reference_medium_code, ex$medium_code)) %>%
      mutate(group = if_else(medium_code == reference_medium_code, "reference", "treatment"),
             group_label = unname(medium_dict[medium_code]))
  }
}

example_runs = examples %>%
  rowwise() %>%
  group_split() %>%
  map_dfr(~ example_points(.x) %>% mutate(panel = .x$panel)) %>%
  group_by(panel, reference, sample, group, group_label) %>%
  summarize(clr = median(clr), n_genes = n(), .groups = "drop") %>%
  mutate(group = factor(group, levels = c("reference", "treatment")))
example_runs %>% count(panel, group_label) %>% print(n = 20)
assertthat::assert_that(n_distinct(example_runs$panel) == nrow(examples), msg = "Well, an example has no run in either of its conditions")

# Panels c to f -----

format_padj = function(p) if (is.na(p)) "Adj. p.val = NA" else if (p < 0.001) "Adj. p.val < 0.001" else sprintf("Adj. p.val = %.3f", p)

example_panel = function(ex){
  points = example_runs %>% filter(panel == ex$panel) %>%
    mutate(group_label = fct_reorder(group_label, as.integer(group)))
  # The figure writes the contrast in the empty half of the panel: the one the boxes are not in
  high = median(points$clr, na.rm = TRUE) > 0
  label_y = if (high) c(-2.3, -3.1) else c(3.1, 2.3)
  annotations = tibble(y = label_y, label = c(sprintf("Log2FC = %.2f", ex$log2fc), format_padj(ex$padj)))
  ggplot(points, aes(x = group_label, y = clr, colour = group)) +
    geom_boxplot(width = 0.5, linewidth = 0.3, outlier.shape = NA) +
    geom_point(size = 0.6, position = position_jitter(width = 0, height = 0)) +
    geom_text(aes(x = -Inf, y = y, label = label), data = annotations, inherit.aes = FALSE,
              hjust = -0.05, size = 5 / .pt) +   # the figure writes them inside the panel, against its left edge
    scale_colour_manual(values = example_colors) +
    scale_y_continuous(limits = clr_limits, breaks = seq(-4, 4, 2), minor_breaks = seq(-3, 3, 2)) +
    labs(title = ex$title, y = "Expression levels\n(median centered log2)") +
    theme_minimal() +
    theme(legend.position = "none", axis.title.x = element_blank(), plot.title = element_text(size = 6, hjust = 0.5),
          panel.grid.major.x = element_blank(), text = element_text(size = 6))
}

panels = examples %>% filter(panel != "a") %>% rowwise() %>% group_split() %>% map(example_panel)
names(panels) = paste0("example_", examples$panel[examples$panel != "a"])
walk(panels, print)

# Panel a: the R-M system gene by gene, with its gene track -----

example_a = examples %>% filter(panel == "a")
rm_genes_table = defenses %>%
  filter(reference == example_a$reference, defense_system == example_a$defense_system) %>%
  left_join(read_bakta_cds(paste0(genome_dir, example_a$reference, "/", example_a$reference, "-bakta/", example_a$reference, ".gff3")) %>%
              transmute(Geneid, contig = Chr, start = Start, end = End, strand = Strand), by = "Geneid") %>%
  filter(!is.na(start)) %>%
  mutate(gene = coalesce(defense_annotation, Geneid))
assertthat::assert_that(nrow(rm_genes_table) > 0, msg = "Well, no gene of the R-M system of panel a is in the Bakta CDS")
# Laid out on the genome's own coordinates (orient_locus, 00-utilities), which is why mirror_if_minus is not asked
# for here: an R-M system has no canonical orientation a reader expects, unlike a CRISPR-Cas locus, so turning it
# would be a liberty rather than a convention. The arrows follow each gene's strand, so a system carried on the minus
# strand reads right to left, as the genome has it.
rm_genes_table = orient_locus(rm_genes_table)
rm_genes_table %>% select(gene, contig, start, end, strand, drawn_start) %>% print(n = 20)

rm_runs = example_points(example_a) %>%
  inner_join(rm_genes_table %>% select(Geneid, gene, x), by = "Geneid")

# One pair of boxes per gene, in the order of the locus: the gene track below carries the coordinate, and the two
# plots are lined up when the panel is composed
# One box per gene and condition: the genes are kept apart by their id, since two genes of a system can carry the
# same annotation (Figure 3A has two Type II MTases), and the annotation is what the axis shows
gene_labels = setNames(rm_genes_table$gene, rm_genes_table$Geneid)

panel_rm_points = rm_runs %>%
  mutate(Geneid = fct_reorder(Geneid, x)) %>%
  ggplot(aes(x = Geneid, y = clr, colour = group)) +
  geom_boxplot(width = 0.6, linewidth = 0.3, outlier.shape = NA, position = position_dodge(width = 0.7)) +
  geom_point(size = 0.6, position = position_dodge(width = 0.7)) +
  scale_colour_manual(values = example_colors) +
  scale_x_discrete(labels = gene_labels) +
  scale_y_continuous(limits = clr_limits, breaks = seq(-4, 4, 2), minor_breaks = seq(-3, 3, 2)) +
  labs(title = example_a$title, y = "Expression levels\n(centered log2)") +
  theme_minimal() +
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.x = element_blank(),
        plot.title = element_text(size = 6, hjust = 0.5), panel.grid.major.x = element_blank(), text = element_text(size = 6))
panel_rm_points

# The gene track under it, on the same coordinate (gene_arrow: 00-utilities)
panel_rm_genes = ggplot() +
  gene_track_layers(rm_genes_table) +   # 00-utilities/figure-helpers.R, with Figures 4C and 5B
  scale_x_continuous(labels = locus_bp_labels(rm_genes_table)) +   # the genome's coordinates, mirrored locus or not
  theme_minimal() +
  theme(legend.position = "none", axis.title = element_blank(), axis.text.y = element_blank(),
        panel.grid = element_blank(), text = element_text(size = 6))
panel_rm_genes

# Panel b: the volcano of that strain and that contrast -----

volcano_data = deseq2 %>%
  filter(reference == example_a$reference, comparison == example_a$comparison, medium == example_a$deseq2_medium) %>%
  mutate(log2fc = pmin(pmax(log2fc, -10), 10),   # the tails are drawn at the edge of the panel, as the figure
         padj = pmax(padj, 1e-15),
         in_system = Geneid %in% rm_genes_table$Geneid)
assertthat::assert_that(nrow(volcano_data) > 0, msg = "Well, the DESeq2 table holds no gene of the contrast of panel b")

panel_volcano = volcano_data %>%
  ggplot(aes(x = log2fc, y = -log10(padj))) +
  geom_point(data = . %>% filter(!in_system), size = 0.1, colour = "lightgrey", alpha = 0.3) +
  geom_point(data = . %>% filter(in_system), size = 0.5, colour = example_colors[["treatment"]]) +
  geom_hline(yintercept = -log10(de_padj_threshold), colour = "darkgrey", linewidth = 0.2) +
  geom_vline(xintercept = c(-de_log2fc_threshold, de_log2fc_threshold), colour = "darkgrey", linewidth = 0.2) +
  scale_x_continuous(limits = c(-10, 10)) +
  labs(x = expression("Log"[2] * "-Fold Change"), y = expression("-Log"[10] * "(adj. p-value)")) +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.minor = element_blank(), text = element_text(size = 6))
panel_volcano

# Save the panels for 00-utilities/figure-panels.R (A to F of Figure 3) -----

saveRDS(c(list(rm_points = panel_rm_points, rm_genes = panel_rm_genes, volcano = panel_volcano), panels),
        paste0(panels_dir, "panels-figure-3-examples.rds"))

# Write the tables -----

write_result_tables(list(examples = examples %>% select(panel, reference, defense_system, medium_label, comparison, n_genes, log2fc, padj),
                         runs = example_runs %>% select(panel, reference, sample, group_label, clr, n_genes),
                         locus = rm_genes_table %>% select(reference, Geneid, gene, contig, start, end, strand)),   # the genome's coordinates
                    counts_file)   # 00-utilities: one sheet per table
