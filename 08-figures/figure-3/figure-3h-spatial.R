# The goal of this script is to draw Figure 3H from the published spatial transcriptomics of an E. coli biofilm
# (Rainbow-seq, Wang et al. 2023). The panel is drawn as two plots, saved side by side and placed together in the
# figure: plankto, the log2 fold change of each system between the biofilm and planktonic cells, and biofilm, its
# expression along the biofilm radius as concentric layers.
#
# Input: supplementary tables 5 (fitted spatial profiles), 6 (planktonic and biofilm TPMs) and 7 (spatial pattern of
# each gene) of that paper, as spatial_table (00-utilities/utilities.R; REVISIONS_SPATIAL_TABLE overrides it).
# Outputs (08-figures/):
#   panels-figure-3h.rds       : the two plots (00-utilities/figure-panels.R draws them)
#   main-03h-spatial.xlsx     : the numbers the two plots show (plankto: the biofilm-to-planktonic log2 fold change of
#                                each system; biofilm: its profile along the radius; patterns: the spatial class of each
#                                gene as that paper calls it), read by 00-utilities/print-statistics.R

remove(list = ls())

# Libraries -----

library(tidyverse)
library(ggforce)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

sys_dict = c( # with TU information
    # Hachiman - BW25113-TU1584, one TU (3568 abpA, 3567 abpB)
    "abpA" = "Hachiman",
    "abpB" = "Hachiman",
    # RnlAB - BW25113-TU1585, one TU; adjacent to Hachiman but divergent, so a separate unit
    "rnlA" = "RnlAB",
    "rnlB" = "RnlAB",
    # EcoKI - BW25113-TU0289, one TU (665 hsdR, 664 hsdM, 663 hsdS)
    "hsdR" = "R-M Type I (EcoKI)",
    "hsdM" = "R-M Type I (EcoKI)",
    "hsdS" = "R-M Type I (EcoKI)",
    # McrBC - BW25113-TU0287, one TU, upstream of EcoKI but a different system
    "mcrB" = "R-M Type IV (McrBC)",
    "mcrC" = "R-M Type IV (McrBC)",
    # McrA - single-gene system, far from McrBC
    "mcrA" = "R-M Type IV (McrA)",
    # Lit - single-gene system
    "lit"  = "Lit",
    # CRISPR-Cas I-E - cascade and adaptation on BW25113-TU1629, cas3 alone on TU1630
    "casA" = "CAS (Class 1 Subtype I-E)",
    "casB" = "CAS (Class 1 Subtype I-E)",
    "casC" = "CAS (Class 1 Subtype I-E)",
    "casD" = "CAS (Class 1 Subtype I-E)",
    "casE" = "CAS (Class 1 Subtype I-E)",
    "cas1" = "CAS (Class 1 Subtype I-E)",
    "cas2" = "CAS (Class 1 Subtype I-E)",
    "cas3" = "Cas3"
  )

# The dictionary stays written out here, because it carries two things Supplementary Table 1 cannot: cas3 grouped apart
# from the cascade (they sit on different transcription units) and the display labels. What it must not do is drift from
# the curation, so the gene names are checked against the "gene_name" column of the E. coli rows of the table, both ways
spatial_gene_names = read_curated(ss = suppl_table_1_ss, sheet = "iModulons defenses", col_types = "c") %>%
  filter(reference == "ecoli", !is.na(gene_name)) %>% pull(gene_name)
assertthat::assert_that(!any(duplicated(spatial_gene_names)),
                        msg = "Well, a gene name is repeated in the E. coli rows of Supplementary Table 1")
assertthat::assert_that(setequal(names(sys_dict), spatial_gene_names),
                        msg = paste0("Well, sys_dict and Supplementary Table 1 disagree on the E. coli defense genes.",
                                     "\n  only in sys_dict: ", paste(setdiff(names(sys_dict), spatial_gene_names), collapse = ", "),
                                     "\n  only in the table: ", paste(setdiff(spatial_gene_names, names(sys_dict)), collapse = ", ")))

# Biofilm vs plankto from raw data -----

# Suppl. table 6 is in TPM
suppl_data_2 = readxl::read_xlsx(spatial_table, sheet = "Supplementary Table 6", skip = 1) %>%
  select(-c(PpyrLBI_high_r1, PpyrLBI_low_r1, PpyrLBI_high_r2, PpyrLBI_low_r2, delta_sapD_periphery_r1, delta_sapD_periphery_r2)) %>%
  gather(key = profile, value = expr, -Gene) %>%
  group_by(profile) %>%
  mutate(pseudocount = min(expr[expr > 0])/100,
         clr = log2((expr + pseudocount) / exp(mean(log(expr + pseudocount))))) %>% 
  ungroup() %>%
  filter(Gene %in% names(sys_dict)) %>%
  mutate(system = sys_dict[Gene]) %>%
  select(profile, gene = Gene, clr, system) %>%
  mutate(type = ifelse(grepl("planktonic", profile), "Planktonic", "Biofilm"))

assertthat::assert_that(all(names(sys_dict) %in% suppl_data_2$gene))

suppl_data_2_summary = suppl_data_2 %>%
  group_by(system, profile, type) %>%
  summarize(clr = median(clr)) %>%
  ungroup()

suppl_data_2_sgnif = suppl_data_2_summary %>%
  group_by(system) %>% 
  summarize(p_value = wilcox.test(clr[type == "Biofilm"], clr[type == "Planktonic"])$p.value) %>%
  arrange(p_value)   # p_value, as the result tables name it, and as 00-utilities/print-statistics.R reads it

plankto_summary = suppl_data_2_summary %>%
  group_by(system) %>%
  summarize(log2FC = median(clr[type == "Biofilm"]) - median(clr[type == "Planktonic"])) %>%
  arrange(log2FC) %>%
  mutate(system = factor(system, levels = system))

panel_h_plankto = plankto_summary %>%
  ggplot() +
  geom_col(aes(x = log2FC, y = system, fill = log2FC, col = log2FC)) +
  scico::scale_fill_scico(palette = "vik", begin = 0.15, end = 0.9, midpoint = 0, limits = c(-1, 1)) +
  scico::scale_colour_scico(palette = "vik", begin = 0.15, end = 0.9, midpoint = 0, limits = c(-1, 1)) +
  scale_x_continuous(breaks = c(-1, 0, 1, 2, 4), limits = c(-1, 5)) +
  coord_fixed() +
  theme_minimal() +
  theme(legend.position = "none") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

panel_h_plankto

# Spatial profiles for biofilms from raw data -----

# Suppl. table 5: Fitted spatial expression profiles of biofilm (log2(TPM+1))
suppl_data = readxl::read_xlsx(spatial_table, sheet = "Supplementary Table 5", skip = 1) %>%
  gather(key = profile, value = expr, -Gene) %>%
  group_by(profile) %>%
  mutate(clr = log2( 2**expr / 2**(mean(expr)))) %>% # expr is already log2!!
  ungroup() %>%
  filter(Gene %in% names(sys_dict)) %>%
  mutate(system = sys_dict[Gene]) %>%
  select(profile, gene = Gene, clr, expr, system)

suppl_data_summary = suppl_data %>%
  group_by(system, profile) %>%
  summarize(clr = median(clr),
            expr = median(expr)) %>%
  ungroup() %>%
  mutate(distance = as.numeric(gsub("fitted_profile_|μm|um", "", profile))) %>%
  mutate(distance = abs(distance - max(distance))) %>%
  group_by(system) %>% 
  mutate(rescaled_clr = (clr - mean(clr))) %>%
  ungroup() %>%
  arrange(desc(distance))

summary(suppl_data_summary$rescaled_clr)

panel_h_biofilm = suppl_data_summary %>%
  ggplot() +
  geom_circle(aes(x0 = 1, y0 = 1, r = distance + 200, col = rescaled_clr, fill = rescaled_clr)) +
  scico::scale_fill_scico(palette = "vik", limits = c(-1.15, 1.15)) +
  scico::scale_colour_scico(palette = "vik", limits = c(-1.15, 1.15)) +
  facet_wrap(~system, nrow = 1) +
  coord_fixed() +
  theme_void()

panel_h_biofilm

# Spatial pattern from classification:
spatial_categories = c(
  "1" = "edge-to-inside",
  "2" = "no-pattern",
  "3" = "middle",
  "4" = "inside-to-edge"
)

suppl_data_spatial = readxl::read_xlsx(spatial_table, sheet = "Supplementary Table 7", skip = 1) %>%
  filter(Gene %in% names(sys_dict)) %>%
  mutate(system = sys_dict[Gene],
         cluster = spatial_categories[as.character(Pattern)])

suppl_data_spatial %>% count(system, cluster) %>% print(n = 50)

# Save the panels for 00-utilities/figure-panels.R (H of Figure 3, drawn as two plots) -----

saveRDS(list(plankto = panel_h_plankto, biofilm = panel_h_biofilm), paste0(panels_dir, "panels-figure-3h.rds"))

# Write the tables -----

# The numbers of the two plots, so that the main-text claims about this panel can be checked without rerunning the
# script (00-utilities/print-statistics.R). The significance shown in the figure is the one the original work
# reports, not p_value here, which is the rank-sum test over the profiles of this reanalysis.
write_result_tables(list(plankto = plankto_summary %>% mutate(system = as.character(system)) %>%
                           left_join(suppl_data_2_sgnif, by = "system"),
                         biofilm = suppl_data_summary %>% select(system, profile, distance, clr, expr, rescaled_clr),
                         patterns = suppl_data_spatial %>% select(gene = Gene, system, pattern = Pattern, cluster)),
                    paste0(tables_dir, "main-03h-spatial.xlsx"))   # 00-utilities: one sheet per table


