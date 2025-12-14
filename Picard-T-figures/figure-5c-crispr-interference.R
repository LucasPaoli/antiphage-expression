# The goal of this script is to look at CRISPR interference assays

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Load input data -----

# Experimental data:
crispr_interference = googlesheets4::read_sheet(ss = "1CMzUDs7XAuHYoCqD-PNrvcFETqywgSHifT0wcbfIDhk", sheet = "Data") %>%
  dplyr::rename(value = `CFU/µg of DNA`)

# Process the input data -----

crispr_interference_points = crispr_interference %>%
  group_by(Strain, Temperature) %>%
  mutate(rate = value/mean(value[Plasmids == "empty"])) %>%
  ungroup() %>%
  mutate(Plasmids = factor(Plasmids, levels = c("empty", "spacer2.2", "controlPAM", "control2.2")))

crispr_interference_bars = crispr_interference_points %>%
  group_by(Strain, Temperature, Plasmids) %>%
  summarize(avg_rate  = mean(rate)) %>%
  ungroup() %>%
  mutate(Plasmids = factor(Plasmids, levels = c("empty", "spacer2.2", "controlPAM", "control2.2")))

# Generate the plot -----

ggplot() +
  geom_col(aes(x = Plasmids, y = avg_rate), data = crispr_interference_bars) +
  geom_jitter(aes(x = Plasmids, y = rate), height = 0, width = 0.2, data = crispr_interference_points) +
  facet_grid(Temperature~Strain) +
  ylab("Interference (normalised to control)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        text = element_text(size = 6))

pairwise.t.test(crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "20C") %>% pull(rate),
                crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "20C") %>% pull(Plasmids),
                p.adjust.method = "fdr")

pairwise.t.test(crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "37C") %>% pull(rate),
                crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "37C") %>% pull(Plasmids),
                p.adjust.method = "fdr")

pairwise.t.test(crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "20C") %>% pull(rate),
                crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "20C") %>% pull(Plasmids),
                p.adjust.method = "fdr")

pairwise.t.test(crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "37C") %>% pull(rate),
                crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "37C") %>% pull(Plasmids),
                p.adjust.method = "fdr")

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/figure-5-interference.pdf", height = 80, width = 100, unit = "mm")  

# Alternative visual -----

ggplot() +
  geom_col(aes(x = Plasmids, y = log2(avg_rate)), data = crispr_interference_bars) +
  geom_jitter(aes(x = Plasmids, y = log2(rate)), height = 0, width = 0.2, data = crispr_interference_points) +
  facet_grid(Temperature~Strain) +
  ylab("Interference (log2FC to control)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        text = element_text(size = 6))

pairwise.t.test(crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "20C") %>% pull(rate) %>% log2,
                crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "20C") %>% pull(Plasmids),
                p.adjust.method = "fdr")

pairwise.t.test(crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "37C") %>% mutate(rate = rate + (min(rate[rate > 0])/10)) %>% pull(rate) %>% log2,
                crispr_interference_points %>% filter(Strain == "ECOR-46" & Temperature == "37C") %>% pull(Plasmids),
                p.adjust.method = "fdr")

pairwise.t.test(crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "20C") %>% pull(rate) %>% log2,
                crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "20C") %>% pull(Plasmids),
                p.adjust.method = "fdr")

pairwise.t.test(crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "37C") %>% pull(rate) %>% log2,
                crispr_interference_points %>% filter(Strain == "BW25113" & Temperature == "37C") %>% pull(Plasmids),
                p.adjust.method = "fdr")
