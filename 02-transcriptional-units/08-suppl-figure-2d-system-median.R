# The goal of this script is to check that the median CLR of a defense system summarises the expression of its genes
# (Figure 2k and Suppl. Figure 4 of the preprint, panel D of Suppl. Figure 2 here): from Figure 3 on, a defense
# system is the median CLR of its genes. Updated methods: condition means (replicate runs averaged, display_samples) of
# the 15 strains; the reference is the transcription units of the same strains (OpDetect TUs, 01-run-opdetect.py,
# instead of the RegulonDB operons of BW25113 alone); and, next to the median of all the genes of the group (the
# preprint), the median of the other genes of the group (leave one out), which does not contain the gene itself (with
# two genes, the median of the group is half the gene).
#   rows: defense systems (2+ genes in the expression), TUs of the genome without defense genes (2+ genes)
#   columns: number of genes of the group (2, 3, 4, 5+)
#   one bin per gene x condition: the gene's CLR against the median of its group; R2 of the linear fit, with the gene
#   (as the preprint) and leave one out
#
# Output: panels-system-median.rds (panel D of Suppl. Figure 2), the same plot in qc/ and suppl-02d-system-median.tsv (R2 per row and
# column)

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

results_dir = tu_results_dir   # 00-utilities: the server steps' results (NAS)
tus_table = paste0(results_dir, "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")   # 01-run-opdetect.py

size_levels = c("2 genes", "3 genes", "4 genes", "5+ genes")
size_class = function(n) factor(ifelse(n >= 5, "5+ genes", paste(n, "genes")), levels = size_levels)

# Load input data -----

expression = picardt_expression(display_samples)   # 00-utilities: condition means (replicate runs averaged)
defenses = read_curated(ss = suppl_table_1_ss, sheet = "Picard-T defenses", col_types = "c") %>% distinct(reference, defense_system, Geneid)
tus = read_tsv(tus_table, show_col_types = FALSE) %>%
  filter(n_genes > 1) %>%
  separate_rows(genes, sep = ",") %>%
  transmute(reference, group = tu_id, Geneid = genes)

# Groups: defense systems; TUs of the genome without defense genes
groups = bind_rows(
  defenses %>% transmute(kind = "Defense systems", reference, group = defense_system, Geneid),
  tus %>% group_by(reference, group) %>% filter(!any(Geneid %in% defenses$Geneid)) %>% ungroup() %>% mutate(kind = "TUs (genome, no defense gene)")) %>%
  semi_join(expression %>% distinct(reference, Geneid), by = c("reference", "Geneid")) %>%
  group_by(kind, reference, group) %>% filter(n() > 1) %>% mutate(n_genes = n()) %>% ungroup()

# Process the input data -----

# Each gene in each condition, against the median of its group with the gene and without it (leave one out)
points = groups %>%
  inner_join(expression %>% select(reference, sample, Geneid, clr), by = c("reference", "Geneid"), relationship = "many-to-many") %>%
  group_by(kind, reference, group, sample) %>%
  mutate(group_median = median(clr),
         loo_median = map_dbl(seq_along(clr), ~ median(clr[-.x]))) %>%
  ungroup() %>%
  mutate(size = size_class(n_genes))

r2 = function(y, x) summary(lm(y ~ x))$r.squared
fits = bind_rows(points %>% mutate(size = "all"), points %>% mutate(size = as.character(size))) %>%
  group_by(kind, size) %>%
  summarize(n_groups = n_distinct(paste(reference, group)), n_points = n(),
            r2_with_gene = r2(clr, group_median), r2_leave_one_out = r2(clr, loo_median), .groups = "drop") %>%
  mutate(size = factor(size, levels = c("all", size_levels))) %>% arrange(kind, size)
print(fits, width = 200)

# Generate the plots -----

labels = fits %>% filter(size != "all") %>%
  mutate(size = factor(size, levels = size_levels),
         label = sprintf("R2 %.2f (with the gene)\nR2 %.2f (leave one out)\n%d groups", r2_with_gene, r2_leave_one_out, n_groups))
system_median = points %>%
  ggplot(aes(x = group_median, y = clr)) +
  geom_bin_2d(bins = 60) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.25, colour = "grey30", linetype = "dashed") +
  geom_text(aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.1, size = 5 / .pt, lineheight = 0.9, data = labels) +
  facet_grid(kind ~ size) +
  scale_fill_gradient(low = "grey85", high = "#0F3C5F", trans = "log10", name = "Genes x\nconditions") +
  coord_fixed() +
  xlab("Median CLR of the group (system or TU), per condition") +
  ylab("CLR of the gene") +
  theme_minimal() +
  theme(text = element_text(size = 6), panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        legend.key.width = unit(2, "mm"))

saveRDS(list(system_median = system_median), paste0(panels_dir, "panels-system-median.rds"))   # panel D of Suppl. Fig. 2
ggsave(paste0(qc_dir, "system-median.pdf"), system_median, height = 90, width = 180, unit = "mm")

# Write the tables -----

fits %>% write_tsv(paste0(tables_dir, "suppl-02d-system-median.tsv"))
