# The goal of this file is to be the single source of truth for the panels of the manuscript figures: which panel of
# which figure comes from which script, under which name in that script's panel file, and at which size it is drawn.
# The manuscript (the figures and their legends) is the reference: the letters below follow it, not the history of the
# code, which lettered the same panels differently in its file names and in its composite layouts.
#
# How it fits the pipeline: each figure script computes its panels and saves them as plot objects,
# saveRDS(list(name = plot, ...), paste0(panels_dir, panels_file)). This file turns those into the panels of the
# paper: save_panel() reads one, applies the shared theme and writes it at its final size in millimetres, and
# render_panels() does them all and names the ones it could not find.
#
# Panel-specific finishing (axis titles, facets, the subset of the data a panel shows) belongs in the script that
# computes the panel, so that a panel file holds the panel as the paper shows it. Only what is shared between panels
# (the theme, the size, the file name) lives here.
#
# Four panels of the paper have no producing script and are deliberately absent from the registry, so that a panel
# missing from it is always something to fix and never something to ignore: the design of the conditions (1I), the
# schematic of an island regulator (4A) and both panels of the spatial study (Suppl. 5) are drawn by hand, and
# the phylogeny of the strains (1E) is rendered from a tree elsewhere.
#
# A panel of the paper that is drawn as two plots stays two plots here: they are saved side by side as, for instance,
# G-pairs.pdf and G-cas.pdf, and placed together when the figure is composed. The code does not assemble them.
#
# status says what is left to do for each row:
#   ready       the panel file exists and holds the object: render_panels() writes it
#   to_migrate  the script computes the panel but does not save it yet (it still writes its own pdf, or the object has
#               to be assembled from two plots); the producer needs one saveRDS line
#   to_port     the panel comes from the paper repository (LucasPaoli/antiphage-expression) and has no script here yet
#   to_write    the panel is in the paper but in neither repository: it has to be written
#
# One coupling between panels is not expressed here: Figure 2C and 2E share one log2 FC axis, which the assembly used
# to set from both panels at once. They are now drawn apart, so the two axes are each panel's own.
#
# width_mm and height_mm are the size of the PLOTTING AREA, not of the file: save_panel() measures what the axis
# titles, the tick labels, the facet strips and the legend of a panel take, and draws the file that much larger
# (panel_device_size, below). Drawn at the size of its box in the figure, a panel with a legend loses that much of its
# plot, and Figure 3J and 3L came out with next to no plotting area at all. So a panel file is a little larger than
# the box the figure gives it, with the decoration around a plotting area of the right size, and the composition
# trims it.
#
# The sizes are measured on the figures themselves, and are the size each panel is drawn at in the paper rather than
# the size its script used to write its own pdf. The five main figures are measured on their pdfs, which are 180 mm
# wide, the full width of the journal: the panel letters give each panel its box and the ink inside the box gives its
# extent, so these are exact to about a millimetre. The supplementary figures have no pdf here and are measured on the
# images embedded in the manuscript (revision v1_5), where they are placed at the 159.2 mm text width, scaled to 180
# mm; the five main figures measured that way came out within a tenth of a millimetre of their pdfs, Figure 1 apart,
# which the manuscript has in an older version than the draft measured here.

library(tibble)
library(ggplot2)
library(dplyr)
library(purrr)
library(stringr)

# As close as possible to the panel as it is placed in the figure: no background of its own (the figure supplies one),
# no margin to trim, and only what every panel shares set here. Everything else - the grid, the legend and where it
# sits, the axis titles - belongs to the script that draws the panel.
panel_theme = theme(text = element_text(size = 6), legend.key.size = unit(2, "mm"),
                    plot.background = element_blank(), panel.background = element_blank(),
                    legend.background = element_blank(), legend.box.background = element_blank(),
                    legend.key = element_blank(), plot.margin = margin(1, 1, 1, 1))

# The registry -----
# panel is the letter the manuscript gives it, with a suffix (G-pairs, G-cas) when the panel is drawn as more than one
# plot; panels_file is the file name in panels_dir (00-utilities); object is the name in the list it holds.

panel_registry = tribble(
  ~figure,    ~panel,       ~panels_file,                   ~object,        ~width_mm, ~height_mm, ~status,
  # Figure 1: the datasets (1A is the species column of 1B; 1E, the phylogeny, and 1I, the design, are not drawn here)
  "main-01",  "B",          "panels-figure-1.rds",          "e",            61,        44,         "ready",
  "main-01",  "C",          "panels-figure-1.rds",          "f",            37,        44,         "ready",
  "main-01",  "D",          "panels-figure-1.rds",          "g",            81,        44,         "ready",
  "main-01",  "F",          "panels-figure-1-picardt.rds",  "contigs",      26,        49,         "ready",
  "main-01",  "G",          "panels-figure-1-picardt.rds",  "systems",      36,        51,         "ready",
  "main-01",  "H",          "panels-figure-1-picardt.rds",  "types",        78,        46,         "ready",
  "main-01",  "J",          "panels-figure-1j.rds",         "overview",     129,       46,         "ready",
  # Figure 2: expression levels, dynamic range and transcription units
  "main-02",  "A",          "panels-figure-2-picardt.rds",  "a",            87,        37,         "ready",
  "main-02",  "B",          "panels-figure-2-picardt.rds",  "d",            87,        17,         "ready",
  "main-02",  "C",          "panels-figure-2-picardt.rds",  "f",            91,        54,         "ready",
  "main-02",  "D",          "panels-imodulons.rds",         "e",            89,        44,         "ready",
  "main-02",  "E",          "panels-imodulons.rds",         "g",            88,        45,         "ready",
  "main-02",  "F",          "panels-tu.rds",                "g_structure",  29,        36,         "ready",
  "main-02",  "G-pairs",    "panels-tu.rds",                "g_pairs",      43,        28,         "ready",
  "main-02",  "G-cas",      "panels-tu.rds",                "h_cas",        42,        20,         "ready",
  "main-02",  "H",          "panels-tu.rds",                "i_within",     50,        35,         "ready",
  "main-02",  "I",          "panels-tu.rds",                "h",            49,        35,         "ready",
  # Figure 3: environmental, physiological and spatial gradients. The two plots of 3H are drawn as the script leaves
  # them: what the paper shows - the broken axis, the significance stars, CRISPR-Cas split into Cas. and Cas3 - is
  # done by hand when the panel is composed, so it is not something missing from the script.
  "main-03",  "A-points",   "panels-figure-3-examples.rds", "rm_points",    60,        34,         "ready",
  "main-03",  "A-genes",    "panels-figure-3-examples.rds", "rm_genes",     58,        11,         "ready",
  "main-03",  "B",          "panels-figure-3-examples.rds", "volcano",      31,        42,         "ready",
  "main-03",  "C",          "panels-figure-3-examples.rds", "example_c",    23,        42,         "ready",
  "main-03",  "D",          "panels-figure-3-examples.rds", "example_d",    18,        42,         "ready",
  "main-03",  "E",          "panels-figure-3-examples.rds", "example_e",    18,        42,         "ready",
  "main-03",  "F",          "panels-figure-3-examples.rds", "example_f",    18,        42,         "ready",
  "main-03",  "G",          "panels-figure-3g.rds",         "g",            78,        42,         "ready",
  "main-03",  "H-plankto",  "panels-figure-3h.rds",         "plankto",      37,        38,         "ready",
  "main-03",  "H-biofilm",  "panels-figure-3h.rds",         "biofilm",      63,        39,         "ready",
  "main-03",  "I",          "panels-hns.rds",               "d_picard",     44,        14,         "ready",
  "main-03",  "J",          "panels-salt.rds",              "a",            53,        42,         "ready",
  "main-03",  "K",          "panels-gene-sets.rds",         "a",            39,        28,         "ready",
  "main-03",  "L",          "panels-hns.rds",               "a",            38,        34,         "ready",
  "main-03",  "M",          "panels-hns.rds",               "b",            45,        63,         "ready",
  "main-03",  "N",          "panels-salt.rds",              "d_markers",    37,        61,         "ready",
  # Figure 4: local regulation (4A, the schematic, is not produced here)
  "main-04",  "B",          "panels-islands.rds",           "a",            70,        34,         "ready",
  "main-04",  "C",          "panels-islands.rds",           "b",            99,        41,         "ready",
  "main-04",  "C-genes",    "panels-islands.rds",           "b_genes",      99,        12,         "ready",
  "main-04",  "D",          "panels-islands.rds",           "c",            74,        60,         "ready",
  "main-04",  "E",          "panels-tf.rds",                "a",            91,        48,         "ready",
  "main-04",  "F",          "panels-tf.rds",                "c",            86,        48,         "ready",
  "main-04",  "G-effects",  "panels-tf.rds",                "d",            116,       37,         "ready",
  "main-04",  "G-activity", "panels-tf.rds",                "b_no_strips",  112,       42,         "ready",
  "main-04",  "H",          "panels-tf.rds",                "e",            61,        44,         "ready",
  "main-04",  "I",          "panels-global-local.rds",      "suppl_known",  59,        39,         "ready",
  # Figure 5: native expression and interference
  "main-05",  "A",          "panels-figure-5ab.rds",        "rank",         40,        31,         "ready",
  "main-05",  "B-points",   "panels-figure-5ab.rds",        "points",       101,       25,         "ready",
  "main-05",  "B-genes",    "panels-figure-5ab.rds",        "genes",        99,        7,          "ready",
  "main-05",  "C",          "panels-figure-5c.rds",         "c",            35,        32,         "ready",
  # Supplementary figures, numbered as in the manuscript (Suppl. 5 is drawn by hand: the treemap of the BW25113
  # defense systems and the schematic of the biofilm sampling)
  "suppl-01", "",           "panels-vst.rds",               "vst",          180,       80,         "ready",
  # Suppl. Figure 2: what a defense transcription unit looks like and whether its genes move together, which is what
  # licenses the median of a system as its profile from Figure 3 on (the promoter and TIR boxes, the iModulon
  # correlations and the gene-to-system fit, which were three figures before the revision)
  "suppl-02", "A",          "panels-tu-suppl.rds",          "promoter_box", 87,        40,         "ready",
  "suppl-02", "B",          "panels-tu-suppl.rds",          "tir_box",      90,        40,         "ready",
  "suppl-02", "C",          "panels-imodulons-suppl.rds",   "correlations", 119,       89,         "ready",
  "suppl-02", "D",          "panels-system-median.rds",     "system_median", 150,      75,         "ready",
  "suppl-03", "A-coverage", "panels-cbass.rds",             "coverage",     180,       53,         "ready",
  "suppl-03", "A-genes",    "panels-cbass.rds",             "genes",        180,       22,         "ready",
  "suppl-03", "B",          "panels-cbass-pairs.rds",       "pairs",        180,       93,         "ready",
  "suppl-04", "",           "panels-figure-3g.rds",         "per_strain",   135,       203,        "ready",
  "suppl-06", "",           "panels-qs.rds",                "qs",           180,       60,         "ready",
  "suppl-07", "",           "panels-sos.rds",               "sos",          180,       115,        "ready",
  "suppl-08", "",           "panels-growth.rds",            "growth",       180,       70,         "ready",
  "suppl-09", "",           "panels-mge.rds",               "mge",          180,       150,        "ready",
  # Suppl. Figure 10: the sigma-factor vignette, the markers the competing-proxies model of Suppl. Fig. 11 reads
  "suppl-10", "A",          "panels-sigma-factors.rds",     "a",            80,        52,         "ready",
  "suppl-10", "B",          "panels-sigma-factors.rds",     "b",            80,        52,         "ready",
  "suppl-10", "C",          "panels-sigma-factors.rds",     "c",            100,       140,        "ready",
  "suppl-11", "",           "panels-proxies.rds",           "proxies",      180,       67,         "ready",
  "suppl-12", "",           "panels-global-local.rds",      "island_shown", 96,        84,         "ready",
  "suppl-13", "",           "panels-tf.rds",                "b_native",     180,       146,        "ready",
  "suppl-14", "A",          "panels-figure-5ab.rds",        "locus_detail", 118,       82,         "ready",
  "suppl-14", "B-genes",    "panels-figure-5ab.rds",        "locus_track",  118,       12,         "ready",
  "suppl-14", "C-genes",    "panels-figure-5ab.rds",        "locus_track_other", 118,  12,         "ready",
  "suppl-15", "",           "panels-figure-5c.rds",         "replicates",   130,       76,         "ready",
  # Suppl. Figure 15: the same defense systems across strains, cited from the last sentence of the CRISPR section
  "suppl-16", "A",          "panels-homologs.rds",          "a",            90,        65,         "ready",
  "suppl-16", "B",          "panels-homologs.rds",          "b",            90,        65,         "ready",
  "suppl-16", "C",          "panels-homologs.rds",          "c",            90,        65,         "ready",
  "suppl-16", "D",          "panels-homologs.rds",          "d",            90,        65,         "ready")

# Writing a panel -----

# A size here has to leave room for the data as well as for the title, the axis and the axis title. At 43 x 13 mm,
# main-02 G-pairs had nothing left for its two rows: the two row labels printed on top of each other and no data was
# drawn at all, and main-04 B did the same at 46 x 19 mm with a two by two facet grid. Both are a little larger than
# their place in the figure, which is settled when the figure is composed.

# A panel keeps the text sizes of the script that drew it, and some of those scripts draw their own figure at a larger
# size (the reporter panels at 8 pt, for instance). Nothing in a panel of the paper is larger than the panel theme, so
# every explicit size is capped at it; blank elements stay blank, and relative sizes (rel()) follow their parent.
cap_text_size = function(p, size = panel_theme$text$size){
  for (nm in names(p$theme))
    if (inherits(p$theme[[nm]], "element_text") && is.numeric(p$theme[[nm]]$size) && !inherits(p$theme[[nm]]$size, "rel"))
      p$theme[[nm]]$size = min(p$theme[[nm]]$size, size)
  p
}

panel_file_name = function(figure, panel)
  paste0(figures_dir, figure, "/", if (panel == "") "panel" else panel, ".pdf")

save_panel = function(figure, panel, plot = NULL){
  key_figure = figure; key_panel = panel   # the arguments are named as the columns they look up
  row = panel_registry %>% filter(.data$figure == key_figure, .data$panel == key_panel)
  assertthat::assert_that(nrow(row) == 1, msg = paste("Well, no single registry entry for", figure, panel))
  assertthat::assert_that(!is.na(row$width_mm) && !is.na(row$height_mm),
                          msg = paste("Well,", figure, row$panel, "has no size yet: set it in panel_registry from the",
                                      "figure it goes into"))
  if (is.null(plot)){
    file = paste0(panels_dir, row$panels_file)
    assertthat::assert_that(file.exists(file), msg = paste("Well, the panel file is missing:", file))
    panels = readRDS(file)
    assertthat::assert_that(row$object %in% names(panels),
                            msg = paste("Well,", row$object, "is not in", file, "- it holds:",
                                        paste(names(panels), collapse = ", ")))
    plot = panels[[row$object]]
  }
  out = panel_file_name(figure, row$panel)
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  plot = cap_text_size(plot + panel_theme) + labs(tag = NULL)   # the tag is the figure's, not the panel's
  size = panel_device_size(plot, row$width_mm, row$height_mm)
  ggsave(out, plot, width = size[["width"]], height = size[["height"]], unit = "mm", bg = "transparent")
  out
}

# The size of everything of a drawing that is not the plotting area: the axis text and titles, the legend outside the
# panel, the facet strips, the spacing between facets and the plot margin. In the gtable of a plot the panels are the
# only cells measured in null units, which convert to zero, so the fixed widths and heights add up to exactly that.
decoration_mm = function(plot, width_mm, height_mm){
  grDevices::pdf(NULL, width = width_mm / 25.4, height = height_mm / 25.4)
  on.exit(grDevices::dev.off(), add = TRUE)
  g = ggplotGrob(plot)
  c(width = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    height = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}

# The size to draw a panel at, so that its PLOTTING AREA comes out the size the registry gives. A panel drawn at the
# size its box has in the figure loses the room its legend and its labels take, and two panels of Figure 3 came out
# with no plotting area left at all. The decoration is measured on the plot itself and added, twice over, because the
# measurement moves a little with the size (a legend of several columns, a wrapped title). The cap is the page: a
# panel asking for more than that has a legend to move or to drop, and growing the file would not fix it.
panel_device_size = function(plot, width_mm, height_mm, max_mm = c(width = 180, height = 240)){
  size = c(width = width_mm, height = height_mm)
  for (pass in 1:2){
    wanted = pmin(c(width = width_mm, height = height_mm) + decoration_mm(plot, size[["width"]], size[["height"]]), max_mm)
    if (max(abs(wanted - size)) < 0.1) break
    size = wanted
  }
  size
}

render_panels = function(figures = NULL){
  rows = panel_registry %>% filter(.data$status == "ready")
  if (!is.null(figures)) rows = rows %>% filter(.data$figure %in% figures)
  # A panel whose script has not been run yet is named and skipped, so that one missing step does not stop the rest
  drawn = map(seq_len(nrow(rows)), ~ try(save_panel(rows$figure[.x], rows$panel[.x]), silent = TRUE))
  failed = map_lgl(drawn, ~ inherits(.x, "try-error"))
  written = unlist(drawn[!failed])
  message(length(written), " panels written to ", figures_dir)
  if (any(failed)){
    message("\n", sum(failed), " panels could not be drawn:")
    walk(which(failed), ~ message("  ", rows$figure[.x], " ", rows$panel[.x], ": ",
                                  str_squish(sub("^Error[^:]*: *", "", drawn[[.x]]))))
  }
  left = panel_registry %>% filter(status != "ready") %>% count(status, figure)
  if (nrow(left) > 0){
    message("\nStill to do (panel_registry):")
    left %>% mutate(line = paste0("  ", figure, ": ", n, " ", status)) %>% pull(line) %>% walk(message)
  }
  invisible(written)
}
