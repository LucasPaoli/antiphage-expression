# The goal of this script is to look at the medcorr between gene expressions

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Process and normalise the RNA-seq data -----

ecoli_rna_seq = read_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/SUMMARY-15-STRAINS-feature-counts-summary.tsv.gz")

ecoli_rna_seq_vst = NULL
for (s in strains_dict){
  tmp_ecoli_rna_seq_spread = ecoli_rna_seq %>%
    filter(reference == s ) %>%
    select(Geneid, run_accession, counts) %>%
    mutate(counts = round(counts)) %>%
    spread(key = run_accession, value = counts)
  
  tmp_ecoli_rna_seq_matrix = tmp_ecoli_rna_seq_spread %>%
    select(-Geneid) %>%
    as.matrix()
  
  tmp_ecoli_rna_seq_vst = DESeq2::vst(tmp_ecoli_rna_seq_matrix, nsub = 4000)
  
  tmp_ecoli_rna_seq_vst_tbl = as_tibble(tmp_ecoli_rna_seq_vst) %>%
    mutate(reference = s, Geneid = tmp_ecoli_rna_seq_spread$Geneid, .before = 1) %>%
    gather(key = run_accession, value = log2_vst, -reference, -Geneid) %>%
    mutate(vst_counts = 2**log2_vst) # retransform the vst data into counts (VST outputs log2 transformed data)
  
  ecoli_rna_seq_vst = rbind(ecoli_rna_seq_vst, tmp_ecoli_rna_seq_vst_tbl)
}

ecoli_rna_seq_normalised = ecoli_rna_seq %>%
  left_join(ecoli_rna_seq_vst) %>%
  mutate(counts_per_kb = vst_counts / (Length/1000)) %>%
  mutate(raw_counts_per_kb = counts / (Length/1000)) %>%
  arrange(desc(raw_counts_per_kb)) %>%
  group_by(reference, run_accession) %>%
  mutate(
    rank_percent = ceiling(1:n()/n()*100),
    raw_clr = log2( (raw_counts_per_kb + .1) / exp(mean(log(raw_counts_per_kb[counts > 0])))),
    clr = log2( (counts_per_kb) / exp(mean(log(counts_per_kb)))),
    zscore = (counts_per_kb - mean(counts_per_kb))/sd(counts_per_kb)
  ) %>%
  ungroup()

table(ecoli_rna_seq_normalised %>% pull(counts) > 0, ecoli_rna_seq_normalised %>% pull(vst_counts) > 0)

p1 = ecoli_rna_seq_normalised %>% 
  group_by(Geneid) %>% 
  summarize(m = mean(raw_clr), v = var(raw_clr)) %>% 
  ggplot(aes(x = m, y = v)) + 
  geom_point(alpha = .3, size = 0.5) + 
  geom_density2d(linewidth = 0.2) + 
  geom_smooth(linewidth = 0.3) +
  ggtitle("CLR-transformed") +
  xlab("Mean") +
  ylab("Variance") +
  scale_y_continuous(limits = c(0, 45), breaks = seq(0, 40, 10)) +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p2 = ecoli_rna_seq_normalised %>% 
  group_by(Geneid) %>% 
  summarize(m = mean(log2_vst), v = var(log2_vst)) %>% 
  ggplot(aes(x = m, y = v)) + 
  geom_point(alpha = .3, size = 0.5) + 
  geom_density2d(linewidth = 0.2) + 
  geom_smooth(linewidth = 0.3) +
  ggtitle("VST-transformed") +
  xlab("Mean") +
  ylab("Variance") +
  scale_y_continuous(limits = c(0, 45), breaks = seq(0, 40, 10)) +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p3 = ecoli_rna_seq_normalised %>% 
  group_by(Geneid) %>% 
  summarize(m = mean(clr), v = var(clr)) %>% 
  ggplot(aes(x = m, y = v)) + 
  geom_point(alpha = .3, size = 0.5) + 
  geom_density2d(linewidth = 0.2) + 
  geom_smooth(linewidth = 0.3) +
  ggtitle("VST & CLR-transformed") +
  xlab("Mean") +
  ylab("Variance") +
  scale_y_continuous(limits = c(0, 45), breaks = seq(0, 40, 10)) +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p1 | p2 | p3

ggsave("/Users/paolil/Pasteur/Projects/RNA-seq/manuscript/material/suppl-figure-X-data-transform.jpg", height = 80, width = 180, unit = "mm", dpi = 600)  

ecoli_rna_seq_normalised %>% 
  select(reference, Chr, Geneid, Start, End, Strand, Length, run_accession, counts, rank_percent, clr) %>%
  write_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz")
