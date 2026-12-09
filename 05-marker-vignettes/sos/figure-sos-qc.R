# The goal of this script is to show the sequencing QC of the SOS induction experiment (supplementary figure, apart from
# the SOS vignette; 01-data-preprocessing/04-sos-experiment.R): per run, the reads assigned to each feature type
# (bars: CDS, rRNA, tmRNA, other RNAs: tRNA and ncRNA, other features), the mapped reads (dashed tick) and the total
# reads (solid tick); runs grouped by strain and condition. Every run is kept in the analyses.
#
# Output: {qc_dir}sos-sequencing-qc.pdf

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

type_colours = c("CDS" = "#8dd3c7", "rRNA" = "#beaed4", "tmRNA" = "#fdc086", "Other RNAs" = "#386cb0", "Other" = "grey50")

# Load input data -----

qc = read_tsv(sos_qc_table, show_col_types = FALSE) %>%   # 04-sos-experiment.R
  arrange(reference, condition, run_accession) %>%
  mutate(type = factor(type, levels = rev(names(type_colours))),
         run = fct_rev(fct_inorder(paste(condition, run_accession))))

qc %>% filter(type == "CDS") %>% group_by(reference, condition) %>%
  summarize(n_runs = n(), median_total = median(total), median_cds_percent = round(median(100 * counts / total), 1), .groups = "drop") %>%
  print()

# Generate the plots -----

runs = qc %>% distinct(reference, condition, run, mapped, total)
qc %>%
  ggplot(aes(y = run)) +
  geom_col(aes(x = counts, fill = type), width = 0.8) +
  geom_errorbar(aes(xmin = mapped, xmax = mapped), linetype = "dashed", linewidth = 0.3, width = 0.8, data = runs) +
  geom_errorbar(aes(xmin = total, xmax = total), linewidth = 0.3, width = 0.8, data = runs) +
  facet_grid(reference ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = type_colours, breaks = names(type_colours), name = "Assigned to") +
  scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale()), expand = expansion(mult = c(0, 0.05))) +
  xlab("Reads (bars: assigned by feature type; dashed: mapped; solid: total)") +
  theme_minimal() +
  theme(text = element_text(size = 6), axis.title.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(), strip.text.y = element_text(angle = 0, face = "bold"), legend.key.size = unit(3, "mm"))

ggsave(paste0(qc_dir, "sos-sequencing-qc.pdf"), height = 20 + 3 * n_distinct(qc$run_accession), width = 150, unit = "mm", limitsize = FALSE)
