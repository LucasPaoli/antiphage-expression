# The goal of this script is to redraw the iModulons panels of Figure 1 for the compendia kept in the revision
# (sp_names, 00-utilities: 11 of the 14 species, the ones with an uncentred expression matrix; the three others have
# only a centred matrix, see 01-data-preprocessing/02-data-process-imodulons-uncentred.R). The designs are
# those of the preprint (iModulons-db-figures/figure-1-imodulons-genomes.R), so that the panels stay comparable with the
# Picard-T panels (Figure 1A-C), which the revision does not change:
#   e. number of contigs per species, by geNomad class (curated "iModulons contig overview" tab of suppl_table_1_ss)
#   f. number of defense systems per species, by localization (prophage first, then the class of their contig)
#   g. treemap of the defense system types of the compendia (area: number of systems)
# The treemap is recomputed from the systems of the 11 species: its tiling, and not only its tiles, changes with them.
#
# Inputs: Supplementary Table 1 alone (suppl_table_1_ss), tabs "iModulons defenses" (the defense genes of the compendia
# that have expression data, and the curated system localization) and "iModulons contig overview" (the geNomad class of
# every contig).
# Outputs (04-imodulons/):
#   panels-figure-1.rds : the three panels as plot objects, e, f and g (00-utilities/figure-panels.R draws them)
#   main-01bcd-imodulons-genomes.xlsx : contigs (per species and class), systems (per species and localization), types (treemap
#                             areas, the number of systems of each defense type), and the systems without a class

remove(list = ls())

# Libraries -----

library(tidyverse)
# treemapify (panel g, as the preprint) and scico (its palette) are loaded with ::, and checked by run-all.R

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

counts_file = paste0(tables_dir, "main-01bcd-imodulons-genomes.xlsx")   # output: one sheet per table

species_factor = function(x) factor(sp_names[x], levels = rev(sort(sp_names)))   # alphabetical, top to bottom

# Load input data -----

# The tab holds the genes of the compendia that have expression data, so there is no filter to apply here
defenses = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
  distinct(reference, defense_system, defense_type, defense_subtype, Geneid = imodulons_gene_Id, system_localization)
references = intersect(names(sp_names), sort(unique(defenses$reference)))   # the 11 compendia of the revision
defenses = defenses %>% filter(reference %in% references)
contigs = read_curated(ss = suppl_table_1_ss, sheet = "iModulons contig overview") %>%
  transmute(reference = as.character(reference), contig = as.character(contig), genomad = as.character(genomad)) %>%
  filter(reference %in% references)
message(sprintf("%d compendia, %d contigs, %d defense systems", length(references), nrow(contigs), n_distinct(defenses$defense_system)))
missing_contigs = setdiff(references, contigs$reference)
if (length(missing_contigs) > 0) warning("No contig in the Sheet for: ", paste(missing_contigs, collapse = ", "))

# Panel e: contigs per species and class -----

contig_counts = contigs %>%
  count(reference, genomad, name = "n_contigs") %>%
  mutate(species = species_factor(reference), genomad = factor(genomad, levels = rev(localization_levels)))
panel_e = contig_counts %>%
  ggplot() +
  geom_col(aes(x = n_contigs, y = species, fill = genomad)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = color_palette_chr, na.value = color_palette_chr[["unknown"]]) +
  xlab("Number of contigs") +
  guides(fill = guide_legend(title = NULL, ncol = 1)) +
  theme_figure(minor_grid_y = TRUE) +
  # panel B carries the legend of its row, and the species names are panel A: the column C reads from too
  theme(legend.position = "right", legend.key.size = unit(2, "mm"), axis.text.y = element_text(face = "italic"))
panel_e

# Panel f: defense systems per species and localization -----

# The localization is curated in the Sheet, one value per system: prophage when any of its genes lies in a provirus,
# else the geNomad class of its contig (00-utilities localization_levels). It used to be recomputed here from the gff,
# the geNomad proviruses and the contig classes; 00-utilities/check-suppl-table-1.R now does that as a test
system_contigs = defenses %>%
  distinct(reference, defense_system, localization = system_localization)
system_contigs %>% count(localization) %>% print()
system_counts = system_contigs %>%
  count(reference, localization, name = "n_defenses") %>%
  mutate(species = species_factor(reference), localization = factor(localization, levels = rev(localization_levels)))
panel_f = system_counts %>%
  ggplot() +
  geom_col(aes(x = n_defenses, y = species, fill = localization)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = color_palette_chr, na.value = color_palette_chr[["unknown"]]) +
  xlab("Number of defense systems") +
  theme_figure(minor_grid_y = TRUE) +
  theme(axis.text.y = element_blank())   # panel B, to its left, names the species for both (Figure 1A)
panel_f

# Panel g: treemap of the defense types -----

# Area: the number of systems of each type in the 11 compendia (the tiling is recomputed from these counts)
type_counts = defenses %>%
  distinct(reference, defense_system, defense_type) %>%
  count(defense_type, name = "n_defenses") %>%
  arrange(desc(n_defenses), defense_type)
type_counts %>% print(n = 50)
panel_g = NULL
if (!requireNamespace("treemapify", quietly = TRUE)) {   # run-all.R checks it before the run
  message("treemapify is not installed: the treemap (panel g) is not drawn. install.packages(\"treemapify\")")
} else {
  panel_g = type_counts %>%
    mutate(family = treemap_family(defense_type)) %>%   # the three fills of the figure, not one per type
    ggplot(aes(area = n_defenses, group = defense_type, fill = family, label = defense_type)) +
    treemapify::geom_treemap() +
    treemapify::geom_treemap_text(colour = "white", place = "centre", grow = TRUE, reflow = TRUE) +
    scale_fill_manual(values = treemap_colors) +
    guides(fill = guide_legend(title = NULL, nrow = 1)) +
    theme(legend.position = "top", legend.key.size = unit(2, "mm"), text = element_text(size = 6))
  print(panel_g)
}

# Save the panels for 00-utilities/figure-panels.R (B, C and D of Figure 1) -----

saveRDS(purrr::compact(list(e = panel_e, f = panel_f, g = panel_g)), paste0(panels_dir, "panels-figure-1.rds"))

# Write the tables -----

write_result_tables(list(contigs = contig_counts %>% transmute(reference, species, class = as.character(genomad), n_contigs) %>% arrange(reference, class),
                         systems = system_counts %>% transmute(reference, species, localization = as.character(localization), n_defenses) %>% arrange(reference, localization),
                         types = type_counts,
                         systems_without_class = system_contigs %>% filter(localization == "unknown") %>%
                           select(reference, defense_system)),
                    counts_file)   # 00-utilities: one sheet per table
