# The goal of this script is to show the transcript-level uncoupling of the NILS08 CBASS TU
# (HNH / SAVED-cyclase-ThiF / JAB) and the ribosome binding sites at the two transitions (OSTIR TIR percentile)
# (differential mRNA decay, Dar & Sorek 2018; Rho-dependent polarity, Richardson 1991). Supplementary (Figure 2i is the
# correlation matrix of the same TU, 02-transcriptional-units/06); the panels are also saved (panels-cbass.rds).
# Coverage: three conditions (merged condition bedgraphs, chosen in 01-cbass-figure-tables.py from the condition means
# of 04-check-cbass-correlations.R), each relative to its median over the cyclase (01: plateau_gene). Runs locally with the NAS mounted
# (bedgraphs read from server_dir).

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths (server_dir: the coverage bedgraphs, NAS mounted)

cbass_tables_file = paste0(tables_dir, "NILS08-CBASS-FIGURE-TABLES.xlsx")   # 01-cbass-figure-tables.py, one sheet per table
# coverage_dir (00-utilities): the condition bedgraphs, on the NAS or in the deposit
smooth_bp = 20    # display only: rolling mean applied to each track's coverage before plotting (bp)

read_locus_coverage = function(run, contig, from, to){
  # per-base depth over the locus from a -bga bedgraph (run: the track, a condition bedgraph)
  read_tsv(file.path(coverage_dir, paste0(run, ".bedgraph.gz")), col_names = c("Chr", "start", "end", "depth"), col_types = "cddd") %>%
    filter(Chr == contig, end > from - 1, start < to) %>%
    mutate(start = pmax(start, from - 1), end = pmin(end, to)) %>%
    reframe(position = unlist(map2(start + 1, end, seq)), depth = rep(depth, end - start)) %>%
    mutate(run = run)
}

# Load input data -----

locus = readxl::read_excel(cbass_tables_file, sheet = "locus")
runs = readxl::read_excel(cbass_tables_file, sheet = "tracks") %>% arrange(order) %>% rename(run = track)   # conditions shown
genes = readxl::read_excel(cbass_tables_file, sheet = "genes") %>% mutate(gene = factor(gene, levels = gene), first_gene = row_number() == 1)
sd_sites = readxl::read_excel(cbass_tables_file, sheet = "sd_sites")
transitions = readxl::read_excel(cbass_tables_file, sheet = "transitions")
core_windows = readxl::read_excel(cbass_tables_file, sheet = "core_windows")

coverage = map_dfr(runs %>% pull(run), read_locus_coverage, contig = locus$contig, from = locus$start, to = locus$end)

assertthat::assert_that(all(count(coverage, run)$n == locus$end - locus$start + 1))

# Process the input data -----

sd_sites = sd_sites %>%
  mutate(position = (sd_start + sd_end) / 2,
         sd_label = paste0("SD ", sd_seq, "\nTIR ", scales::label_ordinal()(round(ostir_tir_percentile)), " pct"))

in_core = function(p) reduce(map2(core_windows$from, core_windows$to, ~ p >= .x & p <= .y), `|`)

coverage_normalised = coverage %>%
  group_by(run) %>%
  arrange(position) %>%
  mutate(core_plateau = median(depth[in_core(position)]),
         smoothed = as.numeric(stats::filter(depth, rep(1/smooth_bp, smooth_bp), sides = 2)),
         log2_rel = log2((smoothed + 1) / (core_plateau + 1))) %>%
  ungroup() %>%
  left_join(runs %>% select(run, order, label)) %>%
  mutate(label = paste0(label, ", plateau ", round(core_plateau), "x"),
         label = fct_reorder(label, order))

coverage_normalised %>% select(run, core_plateau) %>% unique()

run_colors = setNames(c("#2b6cb0", "#c05621", "#2f855a", "#805ad5")[seq_len(nrow(runs))], levels(coverage_normalised$label))

module_labels = tibble(
  label = c(as.character(genes$gene[1]), "SAVED-cyclase-ThiF", as.character(genes$gene[nrow(genes)])),
  position = c((genes$Start[1] + genes$End[1]) / 2, (transitions$to[1] + transitions$from[2]) / 2, (genes$Start[nrow(genes)] + genes$End[nrow(genes)]) / 2)
)

# Generate the plot -----

p_coverage = ggplot() +
  geom_rect(aes(xmin = from, xmax = to, ymin = -Inf, ymax = Inf), fill = "#805ad5", alpha = .1, data = transitions) +
  geom_vline(aes(xintercept = position), color = "grey30", linetype = "dotted", linewidth = 0.3, data = sd_sites %>% filter(!is.na(at_transition))) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.2) +
  geom_line(aes(x = position, y = log2_rel, color = label), linewidth = 0.4, data = coverage_normalised %>% filter(!is.na(log2_rel))) +
  geom_text(aes(x = position, y = 8.2, label = label), size = 2.2, data = module_labels) +
  scale_color_manual(values = run_colors) +
  scale_x_continuous(limits = c(locus$start, locus$end), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-6, 8.6), breaks = seq(-6, 8, 2)) +
  ylab(paste0("log2 coverage relative to\nthe ", core_windows$definition[1], " (median)")) +
  ggtitle(paste0("Smooth window size: ", smooth_bp)) + 
  theme_minimal() +
  theme(text = element_text(size = 6),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "bottom",
        legend.key.height = unit(2, "mm"),
        panel.grid.minor = element_blank()) +
  guides(color = guide_legend(nrow = 1))

p_genes = ggplot() +
  geom_rect(aes(xmin = from, xmax = to, ymin = -Inf, ymax = Inf), fill = "#805ad5", alpha = .1, data = transitions) +
  geom_segment(aes(x = ifelse(Strand == "+", Start, End), xend = ifelse(Strand == "+", End, Start), y = 0, yend = 0, color = first_gene), linewidth = 1.5,
               arrow = arrow(length = unit(1.5, "mm"), type = "closed"), data = genes) +
  geom_text(aes(x = (Start + End) / 2, y = 0.6, label = gene), size = 2.2, data = genes) +
  geom_point(aes(x = position, y = 0, fill = ostir_tir_percentile), shape = 23, size = 1.8, color = "white", stroke = 0.3, data = sd_sites) +
  geom_text(aes(x = position, y = -0.6, label = sd_label, fontface = ifelse(is.na(at_transition), "plain", "bold")),
            size = 1.8, lineheight = 0.9, hjust = ifelse(sd_sites$gene == genes$gene[2], 0, 0.5), nudge_x = ifelse(sd_sites$gene == genes$gene[1], -40, ifelse(sd_sites$gene == genes$gene[2], -20, 0)),
            color = "grey20", data = sd_sites) +
  scale_color_manual(values = c("TRUE" = "grey40", "FALSE" = "#c05621"), guide = "none") +
  scale_fill_gradient(low = "#c53030", high = "#2b6cb0", limits = c(0, 100), breaks = c(0, 50, 100), name = "SD site\nOSTIR TIR\npercentile") +
  scale_x_continuous(limits = c(locus$start, locus$end), expand = c(0, 0), labels = scales::label_comma()) +
  scale_y_continuous(limits = c(-1.1, 0.9)) +
  xlab(paste0(locus$contig, " position (bp)")) +
  theme_minimal() +
  theme(text = element_text(size = 6),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        panel.grid = element_blank(),
        legend.position = "right",
        legend.key.size = unit(2, "mm"))

p_coverage / p_genes + plot_layout(heights = c(3, 1.2))

ggsave(paste0(qc_dir, "cbass-tu-uncoupling.pdf"), height = 110, width = 180, unit = "mm")

# Save the panels for 00-utilities/figure-panels.R (A of Suppl. Figure 3, drawn as two plots) -----

saveRDS(list(coverage = p_coverage, genes = p_genes), paste0(panels_dir, "panels-cbass.rds"))

# Write the table -----

# Panel A of Suppl. Figure 3: the coverage the two plots draw, per position and condition, with the gene track
write_result_tables(list(coverage = coverage_normalised %>%
                           transmute(run, label = as.character(label), position, depth, smoothed, core_plateau, log2_rel) %>%
                           arrange(run, position),
                         genes = genes %>% select(-first_gene) %>% mutate(gene = as.character(gene))),
                    paste0(tables_dir, "suppl-03a-cbass-coverage.xlsx"))   # 00-utilities: one sheet per table
