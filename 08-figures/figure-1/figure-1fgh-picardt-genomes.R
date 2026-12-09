# The goal of this script is to draw the Picard-T panels of Figure 1, the ones the revision does not change
# (Picard-T-figures/figure-1fgh-ecoli-genomes.R of the paper repository, with the paths and the curated inputs of this
# one):
#   f. number of contigs per strain, by geNomad class (curated "Picard-T contig overview" tab of suppl_table_1_ss)
#   g. number of defense systems per strain, by localization (prophage first, then the class of their contig)
#   h. treemap of the defense system types of the 15 strains (area: number of systems)
# The rows of f and g follow the phylogeny of panel E (picardt_phylo_order, 00-utilities), which names the strains for
# both and is rendered from a tree outside this repository.
#
# Inputs: Supplementary Table 1 alone (suppl_table_1_ss), tabs "Picard-T defenses" (the defense genes and the curated
# system localization) and "Picard-T contig overview" (the geNomad class of every contig).
# Outputs (08-figures/):
#   panels-figure-1-picardt.rds : the three panels as plot objects, contigs, systems and types
#   main-01fgh-picardt-genomes.xlsx : contigs (per strain and class), systems (per strain and localization), types (treemap
#                           areas, the number of systems of each defense type), and the systems without a class

remove(list = ls())

# Libraries -----

library(tidyverse)
# treemapify (panel h, as the preprint) and scico (its palette) are loaded with ::, and checked by run-all.R

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

counts_file = paste0(tables_dir, "main-01fgh-picardt-genomes.xlsx")   # output: one sheet per table

strain_factor = function(x) factor(x, levels = rev(picardt_phylo_order))   # the order of the phylogeny, top to bottom

# Load input data -----

defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>%
  distinct(reference, defense_system, defense_type, Geneid, system_localization)
strains = intersect(picardt_phylo_order, sort(unique(defenses$reference)))
defenses = defenses %>% filter(reference %in% strains)
contigs = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T contig overview") %>%
  transmute(reference = as.character(reference), contig = as.character(contig), genomad = as.character(genomad)) %>%
  filter(reference %in% strains)
message(sprintf("%d strains, %d contigs, %d defense systems", length(strains), nrow(contigs), n_distinct(defenses$defense_system)))
missing_contigs = setdiff(strains, contigs$reference)
if (length(missing_contigs) > 0) warning("No contig in the Sheet for: ", paste(missing_contigs, collapse = ", "))

# Panel f: contigs per strain and class -----

contig_counts = contigs %>%
  count(reference, genomad, name = "n_contigs") %>%
  mutate(strain = strain_factor(reference), genomad = factor(genomad, levels = rev(localization_levels)))
panel_contigs = contig_counts %>%
  ggplot() +
  geom_col(aes(x = n_contigs, y = strain, fill = genomad)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = color_palette_chr, na.value = color_palette_chr[["unknown"]]) +
  xlab("Number of contigs") +
  theme_figure(minor_grid_y = TRUE) +
  theme(axis.text.y = element_blank())   # the phylogeny of panel E names the strains for both f and g
panel_contigs

# Panel g: defense systems per strain and localization -----

# The localization is curated in the Sheet, one value per system: prophage when any of its genes lies in a provirus,
# else the geNomad class of its contig (00-utilities localization_levels). It used to be recomputed here from the Bakta
# CDS, the geNomad proviruses and the contig classes; 00-utilities/check-suppl-table-1.R now does that as a test
system_contigs = defenses %>%
  distinct(reference, defense_system, localization = system_localization)
system_contigs %>% count(localization) %>% print()
system_counts = system_contigs %>%
  count(reference, localization, name = "n_defenses") %>%
  mutate(strain = strain_factor(reference), localization = factor(localization, levels = rev(localization_levels)))
panel_systems = system_counts %>%
  ggplot() +
  geom_col(aes(x = n_defenses, y = strain, fill = localization)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = color_palette_chr, na.value = color_palette_chr[["unknown"]]) +
  xlab("Number of defense systems") +
  theme_figure(minor_grid_y = TRUE) +
  guides(fill = guide_legend(title = NULL, ncol = 1)) +
  theme(axis.text.y = element_blank(),   # the phylogeny of panel E names the strains for both f and g
        legend.position = "right", legend.key.size = unit(2, "mm"))   # panel G carries the legend of its row
panel_systems

# Panel h: treemap of the defense types -----

# Area: the number of systems of each type in the 15 strains (the tiling is recomputed from these counts)
type_counts = defenses %>%
  distinct(reference, defense_system, defense_type) %>%
  count(defense_type, name = "n_defenses") %>%
  arrange(desc(n_defenses), defense_type)
type_counts %>% print(n = 50)
panel_types = NULL
if (!requireNamespace("treemapify", quietly = TRUE)) {   # run-all.R checks it before the run
  message("treemapify is not installed: the treemap (panel h) is not drawn. install.packages(\"treemapify\")")
} else {
  panel_types = type_counts %>%
    mutate(family = treemap_family(defense_type)) %>%   # the three fills of the figure, not one per type
    ggplot(aes(area = n_defenses, group = defense_type, fill = family, label = defense_type)) +
    treemapify::geom_treemap() +
    treemapify::geom_treemap_text(colour = "white", place = "centre", grow = TRUE, reflow = TRUE) +
    scale_fill_manual(values = treemap_colors) +
    guides(fill = guide_legend(title = NULL, nrow = 1)) +
    theme(legend.position = "top", legend.key.size = unit(2, "mm"), text = element_text(size = 6))
  print(panel_types)
}

# Save the panels for 00-utilities/figure-panels.R (F, G and H of Figure 1) -----

saveRDS(purrr::compact(list(contigs = panel_contigs, systems = panel_systems, types = panel_types)),
        paste0(panels_dir, "panels-figure-1-picardt.rds"))

# Write the tables -----

write_result_tables(list(contigs = contig_counts %>% transmute(reference, class = as.character(genomad), n_contigs) %>% arrange(reference, class),
                         systems = system_counts %>% transmute(reference, localization = as.character(localization), n_defenses) %>% arrange(reference, localization),
                         types = type_counts,
                         systems_without_class = system_contigs %>% filter(localization == "unknown") %>%
                           select(reference, defense_system)),
                    counts_file)   # 00-utilities: one sheet per table
