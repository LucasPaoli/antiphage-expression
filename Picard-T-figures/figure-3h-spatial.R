# Plot the spatial transcriptomics for ecoli biofilms data (Rainbow-seq)

remove(list = ls())

# Libraries -----

library(tidyverse)
library(ggforce)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

sys_dict = c(
  "abpA" = "Hachiman",
  "abpB" = "Hachiman",
  "lit" = "Lit",
  "yjiT" = "Druantia",
  "hsdM" = "R-M Type IV",
  "hsdR" = "R-M Type IV",
  "hsdS" = "R-M Type IV",
  "mcrA" = "R-M Type IV",
  "mcrB" = "R-M Type IV",
  "mcrC" = "R-M Type IV",
  "symE" = "R-M Type IV",
  "mrr" = "R-M Type IV",
  "rnlA" = "RnlAB",
  "rmlB" = "RnlAB",
  "cas1" = "CAS (Class 1 Subtype I-E)",
  "cas2" = "CAS (Class 1 Subtype I-E)",
  "cas3" = "CAS (Class 1 Subtype I-E)",
  "casA" = "CAS (Class 1 Subtype I-E)",
  "casB" = "CAS (Class 1 Subtype I-E)",
  "casC" = "CAS (Class 1 Subtype I-E)",
  "casD" = "CAS (Class 1 Subtype I-E)",
  "casE" = "CAS (Class 1 Subtype I-E)"
)

# Biofilm vs plankto from raw data -----

# Suppl. table 6 is in TPM
suppl_data_2 = readxl::read_xlsx("/Users/paolil/Pasteur/Projects/spatial-defenses/tables/e_coli/41589_2023_1282_MOESM3_ESM.xlsx", sheet = "Supplementary Table 6", skip = 1) %>%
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

suppl_data_2_summary = suppl_data_2 %>%
  group_by(system, profile, type) %>%
  summarize(clr = median(clr)) %>%
  ungroup()

suppl_data_2_sgnif = suppl_data_2_summary %>%
  group_by(system) %>% 
  summarize(p.value = wilcox.test(clr[type == "Biofilm"], clr[type == "Planktonic"])$p.value) %>%
  arrange(p.value)

suppl_data_2_summary %>%
  group_by(system) %>% 
  summarize(log2FC = median(clr[type == "Biofilm"]) - median(clr[type == "Planktonic"])) %>%
  arrange(log2FC) %>%
  mutate(system = factor(system, levels = system)) %>%
  ggplot() +
  geom_col(aes(x = log2FC, y = system, fill = log2FC, col = log2FC)) +
  scico::scale_fill_scico(palette = "vik", begin = 0.15, end = 0.9, midpoint = 0, limits = c(-1, 1)) +
  scico::scale_colour_scico(palette = "vik", begin = 0.15, end = 0.9, midpoint = 0, limits = c(-1, 1)) +
  xlim(-1, 1) +
  coord_fixed() +
  theme_minimal() +
  theme(legend.position = "none") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3-h-plankto.pdf", height = 15, width = 10 ,unit = 'cm')


# Spatial profiles for biofilms from raw data -----

# Suppl. table 5: Fitted spatial expression profiles of biofilm (log2(TPM+1))
suppl_data = readxl::read_xlsx("/Users/paolil/Pasteur/Projects/spatial-defenses/tables/e_coli/41589_2023_1282_MOESM3_ESM.xlsx", sheet = "Supplementary Table 5", skip = 1) %>%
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

suppl_data_summary %>%
  ggplot() + 
  geom_circle(aes(x0 = 1, y0 = 1, r = distance + 200, col = rescaled_clr, fill = rescaled_clr)) +
  scico::scale_fill_scico(palette = "vik", limits = c(-1, 1)) +
  scico::scale_colour_scico(palette = "vik", limits = c(-1, 1)) +
  facet_wrap(~system, nrow = 1) +
  coord_fixed() +
  theme_void()

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-3-h-biofilm.pdf", height = 5, width = 35 ,unit = 'cm')

# Spatial pattern from classification:
spatial_categories = c(
  "1" = "edge-to-inside",
  "2" = "no-pattern",
  "3" = "middle",
  "4" = "inside-to-edge"
)

suppl_data_spatial = readxl::read_xlsx("/Users/paolil/Pasteur/Projects/spatial-defenses/tables/e_coli/41589_2023_1282_MOESM3_ESM.xlsx", sheet = "Supplementary Table 7", skip = 1) %>%
  filter(Gene %in% names(sys_dict)) %>%
  mutate(system = sys_dict[Gene],
         cluster = spatial_categories[as.character(Pattern)])


View(suppl_data_spatial)


