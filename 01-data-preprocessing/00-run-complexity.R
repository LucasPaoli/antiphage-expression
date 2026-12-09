# The goal of this script is to propose quality flags for the curated run sheet (suppl_table_2_ss, tab
# "Pangenome-based curation", column qc_level) from the library complexity of every Picard-T run, measured on its per-run coverage by
# 00-run-complexity.py (RUN-COMPLEXITY-BEDGRAPHS.tsv: share of the total depth on the top 1% of positions). A
# low-complexity library has most of its reads stacked on few positions (PCR duplicates, or a few transcripts
# dominating), so its gene-level values rest on few independent molecules; in NILS08, such a run (M9 + 2% glucose
# overnight, R1) carries a JAB value 4 log2 units from its replicate and drives the CBASS correlations of Figure 2i.
# The criterion is genome-wide and independent of any gene, and is fixed before looking at the results (max_top_share).
#
# Proposed flag: "low complexity" above max_top_share, else the current qc_level. The pipeline does not write the
# Sheet: copy the column proposed_qc_level (or the changed rows) into qc_level, with a level the analyses leave out
# (01-picardt-correlations.R keeps "good" and "okay"). A condition whose replicates all fail is reported (it would leave
# the analyses): if many conditions of one medium fail, low complexity is a property of the condition rather than of a
# library (check the summary per medium and phase before applying).
#
# Not part of run-all.R (reads every bedgraph on the NAS: run it when the runs change), after the Python step:
#   python 01-data-preprocessing/00-run-complexity.py
#   Rscript 01-data-preprocessing/00-run-complexity.R
#
# Output: results/01-data-preprocessing/
#   RUN-COMPLEXITY.tsv     : run, strain, condition, medium, phase, top 1% share, mean depth, current and proposed qc_level
#   run-complexity.pdf     : top 1% share per run, by medium and phase, threshold dashed

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths (server_dir: the coverage bedgraphs, NAS)

bedgraph_complexity_table = paste0(tables_dir, "RUN-COMPLEXITY-BEDGRAPHS.tsv")   # 00-run-complexity.py
curation = read_curated(ss = suppl_table_2_ss, sheet = "Pangenome-based curation") %>%
  select(run_accession, reference = cluster_strain, qc_level)

top_fraction = 0.01    # the top 1% of positions, as in 00-run-complexity.py (labels)
max_top_share = 0.9    # low complexity: more than 90% of the depth on the top 1% of positions (good NILS08 runs: 48%,
                       # 81%; low-complexity ones: 93%, 96%); fixed before computing the other runs
low_complexity_level = "low complexity"   # qc_level proposed for failing runs (not kept by the analyses)

# Complexity of every run -----

measured = read_tsv(bedgraph_complexity_table, show_col_types = FALSE) %>% select(reference = strain, run_accession, top_share, mean_depth)
runs = curation %>%
  left_join(measured, by = c("reference", "run_accession")) %>%
  mutate(condition = picardt_condition(run_accession, reference),   # 00-utilities: reassigned runs in their strain
         medium = str_extract(run_accession, "(?<=-)M[^-]+"),
         phase = str_extract(run_accession, "[^-]+$"))
message(sprintf("%d curated runs, %d with a bedgraph measured (00-run-complexity.py)", nrow(runs), sum(!is.na(runs$top_share))))
runs %>% filter(is.na(top_share)) %>% count(reference, name = "bedgraphs_missing") %>% print(n = 30)

complexity = runs %>%
  filter(!is.na(top_share)) %>%
  mutate(proposed_qc_level = ifelse(top_share > max_top_share, low_complexity_level, qc_level),
         changed = proposed_qc_level != qc_level)

# Summaries: per medium and phase (a condition-wide pattern is not a bad library), conditions left without a run
complexity %>%
  group_by(medium = medium_dict[medium], phase) %>%
  summarize(runs = n(), median_top_share = round(median(top_share), 3), failing = sum(top_share > max_top_share), .groups = "drop") %>%
  print(n = 30)
complexity %>%
  group_by(reference, condition) %>%
  summarize(runs = n(), kept_before = sum(qc_level %in% c("good", "okay")),
            kept_after = sum(proposed_qc_level %in% c("good", "okay")), .groups = "drop") %>%
  filter(kept_before > 0, kept_after == 0) %>%
  { if (nrow(.) > 0) { warning("conditions left without a run by the proposed flags:"); print(., n = 50) } }
complexity %>% filter(changed) %>% select(reference, run_accession, top_share, qc_level, proposed_qc_level) %>% arrange(desc(top_share)) %>% print(n = 100)

# Write the table and the figure -----

complexity %>%
  select(reference, run_accession, condition, medium, phase, top_share, mean_depth, qc_level, proposed_qc_level, changed) %>%
  arrange(reference, run_accession) %>%
  write_tsv(paste0(tables_dir, "RUN-COMPLEXITY.tsv"))

complexity %>%
  mutate(medium = factor(coalesce(unname(medium_dict[medium]), medium))) %>%
  ggplot(aes(x = top_share, y = medium, colour = proposed_qc_level == low_complexity_level)) +
  geom_vline(xintercept = max_top_share, linetype = "dashed", linewidth = 0.3) +
  geom_point(size = 0.8, alpha = 0.7, position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  facet_wrap(~ phase, ncol = 1) +
  scale_colour_manual(values = c("FALSE" = "grey40", "TRUE" = "#CA8258"), labels = c("kept", low_complexity_level), name = NULL) +
  labs(x = paste0("Share of the depth on the top ", top_fraction * 100, "% of positions"), y = NULL,
       subtitle = sprintf("%d runs; dashed: threshold (%.2f)", nrow(complexity), max_top_share)) +
  theme_minimal() +
  theme(text = element_text(size = 7), legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(paste0(qc_dir, "run-complexity.pdf"), height = 120, width = 120, unit = "mm")
