# The goal of this script is to draw Suppl. Figure 1, how the transformation of the counts stabilises the variance:
# the mean and the variance of every gene across the runs, under the three transformations the pipeline goes through
# (Picard-T-figures/data-process-transcripto.R of the paper repository). Left to right:
#   1. CLR of the counts per kb, with no variance stabilisation
#   2. the DESeq2 variance stabilising transformation of the counts (blind, per strain)
#   3. the transformation the paper uses: VST, back to the count scale, per kb, then CLR per run
# A transformation stabilises the variance when the cloud is flat: the variance of a gene does not follow its mean.
#
# Input: the Picard-T runs of the paper's pipeline (picardt_runs_table: counts, gene lengths and the published CLR)
# Outputs:
#   01-data-preprocessing/panels-vst.rds : the three plots as one patchwork (00-utilities/figure-panels.R)
#   suppl-01-transforms.xlsx : the mean and the variance of every gene under each transformation

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)
# DESeq2 (Bioconductor) is used through vst(); run-all.R checks it

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

counts_file = paste0(tables_dir, "suppl-01-transforms.xlsx")   # output: one sheet per table

variance_limits = c(0, 45)   # the shared y axis of the three panels, as the figure
vst_nsub = 4000              # the genes DESeq2::vst fits the dispersions on, as 01-data-preprocessing/from-counts/01-process-transcripto.R

# Load input data -----

runs = read_tsv(picardt_runs_table, show_col_types = FALSE) %>%
  select(reference, Geneid, Length, run_accession, counts)
assertthat::assert_that(nrow(runs) > 0, msg = "Well, the Picard-T runs table is empty")
message(sprintf("%d rows: %d strains, %d genes, %d runs", nrow(runs), n_distinct(runs$reference),
                n_distinct(runs$Geneid), n_distinct(runs$run_accession)))

# The three transformations, strain by strain -----

# One strain at a time: the counts of its runs as a genes x runs matrix, as the paper transforms them
transform_strain = function(strain){
  x = runs %>% filter(reference == strain)
  wide = x %>% pivot_wider(id_cols = c(Geneid, Length), names_from = run_accession, values_from = counts)
  counts = as.matrix(wide %>% select(-Geneid, -Length))
  rownames(counts) = wide$Geneid
  mode(counts) = "integer"
  keep = !apply(is.na(counts), 1, any)
  counts = counts[keep, , drop = FALSE]
  length_bp = wide$Length[keep]

  per_kb = sweep(counts, 1, length_bp / 1000, "/")
  raw_clr = sweep(log2(per_kb + 0.1), 2, colMeans(log2(per_kb + 0.1)))   # the counts per kb, centred per run
  # The transformation of the published table, as 01-data-preprocessing/from-counts/01-process-transcripto.R does it: vst() fits the
  # dispersions on vst_nsub genes, and not varianceStabilizingTransformation(), which fits them on every gene
  vst = DESeq2::vst(counts, nsub = min(vst_nsub, nrow(counts)))
  vst_per_kb = vst - log2(length_bp / 1000)
  vst_clr_values = sweep(vst_per_kb, 2, colMeans(vst_per_kb))   # back to counts, per kb, then CLR per run

  summarise_matrix = function(m, transform)
    tibble(reference = strain, Geneid = rownames(counts), transform = transform,
           mean = rowMeans(m), variance = apply(m, 1, var))
  bind_rows(summarise_matrix(raw_clr, "CLR-transformed"),
            summarise_matrix(vst, "VST-transformed"),
            summarise_matrix(vst_clr_values, "VST & CLR-transformed"))
}

transform_levels = c("CLR-transformed", "VST-transformed", "VST & CLR-transformed")
gene_variance = map_dfr(sort(unique(runs$reference)), transform_strain) %>%
  mutate(transform = factor(transform, levels = transform_levels))
gene_variance %>% group_by(transform) %>%
  summarize(n_genes = n(), median_mean = median(mean), median_variance = median(variance),
            corr_mean_variance = cor(mean, variance, method = "spearman"), .groups = "drop") %>% print()

# The panel: one plot per transformation -----

transform_plot = function(name) gene_variance %>%
  filter(transform == name) %>%
  ggplot(aes(x = mean, y = variance)) +
  geom_point(alpha = 0.3, size = 0.5) +
  geom_density2d(linewidth = 0.2) +
  geom_smooth(linewidth = 0.3) +
  scale_y_continuous(limits = variance_limits, breaks = seq(0, 40, 10)) +
  labs(title = name, x = "Mean", y = "Variance") +
  theme_minimal() +
  theme(text = element_text(size = 6), plot.title = element_text(size = 6), panel.grid.minor = element_blank())

panel_vst = wrap_plots(map(transform_levels, transform_plot), nrow = 1)
panel_vst

# Save the panel for 00-utilities/figure-panels.R (Suppl. Figure 1) -----

saveRDS(list(vst = panel_vst), paste0(panels_dir, "panels-vst.rds"))

# Write the tables -----

write_result_tables(list(gene_variance = gene_variance %>% mutate(transform = as.character(transform))),
                    counts_file)   # 00-utilities: one sheet per table
