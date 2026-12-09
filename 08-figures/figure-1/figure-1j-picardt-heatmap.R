# The goal of this script is to draw panel J of Figure 1, the overview of the dataset: the median expression of every
# defense system of every strain, in every run, as a heatmap of strains (columns) by condition and replicate (rows). It is
# Picard-T-figures/figure-1j-heatmap.R of the paper repository, with the paths and the inputs of this one.
#
# Two versions are drawn. The panel is the bare heatmap, the one the figure places; the strain names, the axis titles
# and the colour bar are set when the figure is composed. The labelled version, strips and legend included, goes to
# results/qc/ so that the panel can be read on its own.
#
# Inputs: the processed transcriptomics table (from-counts/01), the run curation (suppl_table_2_ss, tab "Pangenome-based
# curation") and the curated defense genes (suppl_table_1_ss, tab "Picard-T defenses")
# Outputs:
#   08-figures/panels-figure-1j.rds : the panel as a plot object (00-utilities/figure-panels.R draws it)
#   qc/picardt-defense-heatmap.pdf : the same heatmap with its strips, axes and legend

remove(list = ls())

# Libraries -----

library(tidyverse)
# scico (the vik palette of the paper) is loaded with ::, and checked by run-all.R

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions



# Load input data -----

defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, Geneid, defense_system)

# Every run, whether the curation passed it or not, as figure-1j-heatmap.R of the paper repository draws them: a run
# the curation did not pass keeps its row and loses its value, and its tiles come out in na.value, grey. The panel is
# the overview of the dataset, so what was sequenced and set aside belongs on it.
# That is why this reads the processed table and the curation rather than picardt_expression("runs"), which is the
# passed runs alone: 01-picardt-correlations.R drops the others before it computes the CLR it writes.
curation = read_curated(ss = suppl_table_2_ss, sheet = "Pangenome-based curation") %>%
  select(run_accession, reference = cluster_strain, qc_level)
qc_levels = c("good", "okay")   # as 01-data-preprocessing/01-picardt-correlations.R
# The curation is the list of runs, and the expression is joined onto it rather than the other way round. A run the
# curation did not pass is dropped upstream, by the primary analysis the counts come from, so most of them are not in
# the processed table at all: joined the other way round they left a hole in the panel instead of a grey tile, and
# only the few that did reach the table came out grey.
expression = read_tsv(picardt_runs_table, col_select = c(reference, Geneid, run_accession, clr), show_col_types = FALSE) %>%
  right_join(curation, by = c("reference", "run_accession")) %>%
  mutate(clr = if_else(qc_level %in% qc_levels, clr, NA_real_))
not_passed = curation %>% filter(!qc_level %in% qc_levels)
message(sprintf("%d runs of %d strains in the curation, %d of them it did not pass and %d with no counts at all; both drawn grey",
                nrow(curation), n_distinct(curation$reference), nrow(not_passed),
                nrow(anti_join(curation, expression %>% filter(!is.na(Geneid)), by = c("reference", "run_accession")))))

# One tile per strain, run and defense system: the median CLR of the genes of the system in that run.
#
# The rows are the replicate slot of the design: R1, R2 and R3, the three replicates every strain was run in in
# every condition. The grid is completed over them, so a cell is always three rows and the panel is a regular block.
#
# This is the third row id, and the first two were both wrong for the same reason: the B of a run name is the code of
# its STRAIN (picardt_strain_codes), not of a batch. The run accession is therefore unique to one strain, and since
# facet_grid shares a free scale along a row, a facet row held every run of every strain as a level, about thirty of
# them, each strain's tiles drawn a few thirtieths of the way down their cell: thin bands with white between them.
# Ranking the runs within a strain packed each cell from the top, but then a cell was as tall as the number of runs
# that strain happens to have, and that is not three everywhere: the curation reassigns a run whose reads are those
# of another strain, so one strain gains a replicate and the one it was labelled as loses it. The facet row was then
# as tall as the busiest cell and every other cell trailed white.
#
# The replicate slot has neither problem. A reassigned run keeps the R of its label, so it lands in that slot of the
# strain it was reassigned to, beside that strain's own run of the same slot if there is one; the two are drawn as
# one tile, as figure-1j-heatmap.R of the paper repository draws them. A slot the curation left empty, because the
# run that would have filled it belongs to another strain, has no value and comes out grey - the same grey as a run
# the curation did not pass, which is what it is: a replicate of the design with nothing to show.
#
# Every run of the curation gets a tile for each of its strain's systems, whether the processed table holds its
# counts or not: the grid is the curation crossed with the systems, and the values are joined onto it.
system_clr = expression %>%
  inner_join(defenses, by = c("reference", "Geneid")) %>%
  group_by(reference, run_accession, defense_system) %>%
  summarize(clr = median(clr), .groups = "drop")   # no na.rm: a system with a gene without a value is grey
slots = curation %>%
  mutate(facet = paste0(run_medium(run_accession), ":", str_extract(run_accession, "[^-]+$")),
         replicate = str_match(run_accession, "^B[^-]+-M[^-]+-(R[^-]+)-[^-]+$")[, 2])
assertthat::assert_that(!anyNA(slots$replicate),
                        msg = paste("Well, these run names are not B{strain}-M{medium}-R{replicate}-{phase}:",
                                    paste(head(slots$run_accession[is.na(slots$replicate)], 5), collapse = ", ")))
heat = slots %>%
  inner_join(defenses %>% distinct(reference, defense_system), by = "reference", relationship = "many-to-many") %>%
  left_join(system_clr, by = c("reference", "run_accession", "defense_system")) %>%
  mutate(clr = if_else(qc_level %in% qc_levels, clr, NA_real_)) %>%
  group_by(reference, facet, replicate, defense_system) %>%
  summarize(clr = median(clr), runs = n_distinct(run_accession), .groups = "drop") %>%
  complete(nesting(reference, defense_system), facet, replicate) %>%   # the slots of the design with no run: grey
  mutate(replicate = factor(replicate, levels = sort(unique(replicate))))

shared = heat %>% filter(runs > 1) %>% distinct(reference, facet, replicate, runs)
if (nrow(shared) > 0)
  message(nrow(shared), " slot(s) hold more than one run, a reassigned run beside the strain's own, drawn as one tile: ",
          paste0(unique(paste0(shared$reference, " ", shared$facet, " ", shared$replicate)), collapse = "; "))
message(sprintf("%.1f%% of the tiles are grey: %d slot(s) the curation did not pass or left empty, of %d",
                100 * mean(is.na(heat$clr)),
                n_distinct(heat %>% filter(is.na(clr)) %>% select(reference, facet, replicate)),
                n_distinct(heat %>% select(reference, facet, replicate))))
heat = heat %>% select(-runs)
assertthat::assert_that(!any(str_detect(heat$facet, "^NA:")), msg = "Well, a run name holds no medium code of medium_dict")
message(sprintf("%d tiles: %d strains, %d replicate slots a condition, %d systems", nrow(heat),
                n_distinct(heat$reference), nlevels(heat$replicate), n_distinct(heat$defense_system)))

# The conditions run down the rows in the order of the figure: the media of medium_dict, exponential before overnight
facet_levels = as.vector(t(outer(unname(medium_dict), c("Expo", "ON"), paste, sep = ":")))
heat = heat %>% mutate(facet = factor(facet, levels = intersect(facet_levels, unique(facet))))

# Panel j -----

fill_scale = if (requireNamespace("scico", quietly = TRUE)) {   # the vik palette of the paper
  scico::scale_fill_scico(palette = "vik", midpoint = 0, na.value = "grey80", breaks = seq(-8, 6, by = 2))
} else {
  message("scico is not installed: the heatmap falls back on a built-in diverging scale. install.packages(\"scico\")")
  scale_fill_gradient2(low = "#2E2585", mid = "white", high = "#7D2E2E", midpoint = 0, na.value = "grey80", breaks = seq(-8, 6, by = 2))
}

heatmap_layers = list(
  # colour = NA, not white: this heatmap draws 4,856 tiles in 129 x 46 mm, so a tile is thinner than the border that
  # geom_tile puts around it by default (linewidth 0.1), and white borders erased the fills. The panel came out blank
  # in a pdf viewer and barely visible in another. Every other heatmap here sets its own linewidth and keeps its borders
  geom_tile(aes(y = replicate, x = defense_system, fill = clr), colour = NA),
  facet_grid(facet ~ reference, scales = "free", space = "free", switch = "both"),
  fill_scale
)   # space = "free" already makes every facet as wide and as tall as its tiles, so the tiles are square without
    # coord_fixed(), which newer ggplot2 refuses next to free scales

panel_j = heat %>%
  ggplot() + heatmap_layers +
  theme_void() +
  theme(axis.text = element_blank(), strip.text = element_blank(),
        panel.spacing = unit(0.1, "mm"), legend.position = "none")
panel_j

# The same heatmap, readable on its own -----

heat %>%
  ggplot() + heatmap_layers +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.title = element_blank(),
        strip.text.y.left = element_text(angle = 0),
        panel.spacing = unit(0.5, "mm"), legend.position = "bottom", text = element_text(size = 6))
ggsave(paste0(qc_dir, "picardt-defense-heatmap.pdf"), height = 150, width = 450, unit = "mm", limitsize = FALSE)

# Save the panel for 00-utilities/figure-panels.R (J of Figure 1) -----

saveRDS(list(overview = panel_j), paste0(panels_dir, "panels-figure-1j.rds"))

# Write the table -----

# Panel J of Figure 1: one row per cell of the heatmap, the median CLR of a defense system in one slot of the design
write_result_tables(list(overview = heat %>%
                           arrange(reference, facet, replicate, defense_system) %>%
                           transmute(reference, facet = as.character(facet), replicate = as.character(replicate),
                                     defense_system, clr)),
                    paste0(tables_dir, "main-01j-picardt-overview.xlsx"))   # 00-utilities: spills to tsv.gz if large
