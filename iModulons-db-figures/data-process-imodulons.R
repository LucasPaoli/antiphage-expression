# The goal of this script is to generate the imodulons expression summary

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

read_gff_wrapper = function(path = "/Users/paolil/Pasteur/Projects/RNA-seq/data/genomes/imodulons-references/", species = imodulons_genomes_dict){
  # This function reads, processes and compiles the gff annotation files..
  res = NULL
  for (s in names(species)){
    t = ape::read.gff(paste0(path, s, '/', species[s],  '/', species[s], '-genomic.gff')) %>%
      mutate(id = gsub("ID=cds-|ID=gene-|;.*", "", attributes), 
             gene = ifelse(grepl("Parent=", attributes), gsub(".*Parent=gene-|;.*", "", attributes), NA), 
             locus_tag = ifelse(grepl(";locus_tag=", attributes), gsub(".*locus_tag=|;.*", "", attributes), NA), 
             old_locus_tag = ifelse(grepl(";old_locus_tag=", attributes), gsub(".*old_locus_tag=|;.*", "", attributes), NA), 
             gene_name = ifelse(grepl("gene=", attributes), gsub(".*gene=|;.*", "", attributes), NA), 
             gene_product = ifelse(grepl("product=", attributes), gsub(".*product=|;.*", "", attributes), NA))
    tprot = t %>%
      filter(type %in% c("CDS", "pseudogene")) %>%
      mutate(protein = ifelse(type == "CDS", id, NA),
             gene = ifelse(type == "pseudogene", id, gene)) %>%
      filter(!(gene %in% gene[duplicated(gene)] & type == "pseudogene")) %>%
      select(seqid, start, end, strand, gene, protein, gene_name, gene_product) %>%
      mutate(reference = s, .before = 1)
    tgene = t %>%
      filter(type %in% c("gene", "pseudogene")) %>%
      select(seqid, start, end, strand, locus_tag, old_locus_tag) %>%
      mutate(locus_tag = gsub(".*%2C", "", locus_tag),
             old_locus_tag = gsub(".*%2C", "", old_locus_tag))
    res = rbind(res, left_join(tprot, tgene))
  }
  return(as_tibble(res))
}

read_imodulons_expression = function(path = "/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/", species = imodulons_dataset_dict){
  # This function reads, processes and compiles the imodulons annotation files..
  res = NULL
  for (s in names(species)){
    log_tpm = read_csv(paste0(path, species[s],  '/log_tpm.csv')) %>% 
      dplyr::rename(im_gene_id = `...1`) %>% 
      gather(key = run_accession, value = im_logtpm, -im_gene_id) %>% 
      mutate(reference = s, .before = 1)
    res = rbind(res, log_tpm)
  }
  return(res)
}

read_imodulons_data = function(path = "/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/", species = imodulons_dataset_dict){
  # This function reads, processes and compiles the imodulons annotation files..
  res = NULL
  for (s in names(species)){
    im = read_csv(paste0(path, species[s],  '/gene_presence_list.csv')) %>% select(iModulon, im_gene_id = Gene) %>% mutate(reference = s, .before = 1)
    res = rbind(res, im)
  }
  return(res)
}

read_trn_data = function(path = "/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/", species = imodulons_dataset_dict){
  # This function reads, processes and compiles the imodulons annotation files..
  res = NULL
  for (s in names(species)){
    trn = read_csv(paste0(path, species[s],  '/trn.csv'))
    if (all(c("regulator", "gene_id") %in% names(trn))){
      trn = trn %>% select(regulator, im_gene_id = gene_id)
    }
    res = rbind(res, trn %>% mutate(reference = s, .before = 1))
  }
  return(res)
}

# Create map between GFF info and expression data -----

imodulons_gff = read_gff_wrapper()

imodulons_expression = read_imodulons_expression()

imodulons_gff = imodulons_gff %>%
  mutate(im_gene_id = case_when(
    gene %in%imodulons_expression$im_gene_id ~ gene,
    protein %in%imodulons_expression$im_gene_id ~ protein,
    old_locus_tag %in%imodulons_expression$im_gene_id ~ old_locus_tag,
    .default = NA
  )) %>%
  mutate(length = end - start + 1, .before = 5)

imodulons_gff %>% filter(is.na(im_gene_id)) %>% pull(reference) %>% table

imodulons_gff_nona = imodulons_gff %>% 
  filter(!is.na(im_gene_id)) %>%
  arrange(desc(length)) %>%
  filter(!duplicated(im_gene_id))

imodulons_expression_im_gene_ids = imodulons_expression %>%
  select(reference, im_gene_id) %>%
  unique

imodulons_expression_missing_in_gff = imodulons_expression_im_gene_ids %>%
  filter(!im_gene_id %in% imodulons_gff$gene & !im_gene_id %in% imodulons_gff$protein & !im_gene_id %in% imodulons_gff$old_locus_tag)

imodulons_expression_missing_in_gff %>% pull(reference) %>% table

# Add iModulons membership -----

imodulons_membership = read_imodulons_data() %>%
  group_by(reference, im_gene_id) %>%
  summarize(iModulon = paste0(iModulon, collapse = ";")) %>%
  ungroup()
imodulons_membership %>% filter(!im_gene_id %in%imodulons_expression_im_gene_ids$im_gene_id)
table(imodulons_membership$reference)
imodulons_expression_im_gene_ids %>% filter(!im_gene_id %in% imodulons_membership$im_gene_id) %>% pull(reference) %>% table

# Gene TRN -----

trns = read_trn_data() %>%
  group_by(reference, im_gene_id) %>%
  summarize(regulator = paste0(regulator, collapse = ";")) %>%
  ungroup()
table(trns$reference)
trns %>% filter(!im_gene_id %in%imodulons_expression_im_gene_ids$im_gene_id) %>% pull(reference) %>% table

# Check defense systems -----

imodulons_defenses = get_imodulons_defense()

imodulons_defenses_metadata = imodulons_defenses %>% 
  left_join(imodulons_gff_nona %>% select(reference, seqid, Geneid = protein, im_gene_id)) %>% 
  mutate(in_expression_data = im_gene_id %in% imodulons_expression_im_gene_ids$im_gene_id) %>%
  left_join(imodulons_membership) %>%
  left_join(trns)

# Process expression data -----

imodulons_expression_normalised = NULL
for (s in names(imodulons_genomes_dict)){
  message(paste0("Processing species: ", s))
  tmp_imodulons_expression = imodulons_expression %>%
    filter(reference == s) %>%
    left_join(imodulons_gff_nona %>% select(im_gene_id, length)) %>%
    filter(!is.na(length)) %>%
    mutate(im_tpm = 2**im_logtpm) %>%
    group_by(run_accession) %>%
    mutate(im_tpk = im_tpm*(sum(im_tpm))) %>%
    ungroup() %>%
    mutate(im_counts = round(im_tpk*(length/10**3)))
  
  print(paste0("What is the minimum count? ", min(tmp_imodulons_expression$im_counts)))
  print(paste0("How many counts are equal to 0? ", nrow(tmp_imodulons_expression %>% filter(im_counts == 0))))
  
  tmp_imodulons_expression_spread = tmp_imodulons_expression %>%
    select(im_gene_id, run_accession, im_counts) %>%
    spread(key = run_accession, value = im_counts)
  
  tmp_imodulons_expression_matrix = tmp_imodulons_expression_spread %>%
    select(-im_gene_id) %>%
    as.matrix()
  
  tmp_imodulons_expression_vst = DESeq2::vst(tmp_imodulons_expression_matrix, fitType='mean')
  
  tmp_imodulons_expression_vst_tbl = as_tibble(tmp_imodulons_expression_vst) %>%
    mutate(reference = s, im_gene_id = tmp_imodulons_expression_spread$im_gene_id, .before = 1) %>%
    gather(key = run_accession, value = log2_vst, -reference, -im_gene_id) %>%
    mutate(vst_counts = 2**log2_vst) # retransform the vst data into counts (VST outputs log2 transformed data)
  
  tmp_imodulons_expression_normalised = left_join(tmp_imodulons_expression, tmp_imodulons_expression_vst_tbl) %>%
    mutate(counts_per_kb = vst_counts / (length/1000)) %>%
    arrange(desc(im_tpk)) %>%
    group_by(reference, run_accession) %>%
    mutate(
      rank_percent = ceiling(1:n()/n()*100),
      raw_clr = log2( (im_tpk + .1) / exp(mean(log(im_tpk[im_counts > 0])))),
      clr = log2( (counts_per_kb) / exp(mean(log(counts_per_kb)))),
      zscore = (counts_per_kb - mean(counts_per_kb))/sd(counts_per_kb)
    ) %>%
    ungroup()
  
  imodulons_expression_normalised = rbind(imodulons_expression_normalised, tmp_imodulons_expression_normalised)
}

imodulons_expression_normalised %>%
  group_by(run_accession) %>%
  summarize(m = mean(im_logtpm)) %>%
  pull(m) %>%
  summary()

imodulons_expression_normalised %>%
  group_by(run_accession) %>%
  summarize(m = mean(clr)) %>%
  pull(m) %>%
  summary()

p1 = imodulons_expression_normalised %>% 
  group_by(im_gene_id) %>% 
  summarize(m = mean(im_logtpm), v = var(im_logtpm)) %>% 
  ggplot(aes(x = m, y = v)) + 
  geom_point(alpha = .3, size = 0.5) + 
  geom_density2d(linewidth = 0.2) + 
  geom_smooth(linewidth = 0.3) +
  ggtitle("iModulons LogTPM") +
  xlab("Mean") +
  ylab("Variance") +
  scale_y_continuous(limits = c(0, 45), breaks = seq(0, 40, 10)) +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p2 = imodulons_expression_normalised %>% 
  group_by(im_gene_id) %>% 
  summarize(m = mean(clr), v = var(clr)) %>% 
  ggplot(aes(x = m, y = v)) + 
  geom_point(alpha = .3, size = 0.5) + 
  geom_density2d(linewidth = 0.2) + 
  geom_smooth(linewidth = 0.3) +
  ggtitle("CLR with VST") +
  xlab("Mean") +
  ylab("Variance") +
  scale_y_continuous(limits = c(0, 45), breaks = seq(0, 40, 10)) +
  theme_minimal() +
  theme(text = element_text(size = 6),
        panel.grid.minor = element_blank())

p1 | p2

# write files -----

imodulons_expression_normalised %>% select(reference, run_accession, im_gene_id, im_logtpm, rank_percent, clr) %>% write_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-EXPRESSION.tsv.gz")
imodulons_gff_nona %>% write_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-GFFs.tsv.gz")
imodulons_membership %>% write_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz")
imodulons_defenses_metadata %>% write_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-DEFENSES-SUMMARY.tsv.gz")
trns %>% write_tsv("/Users/paolil/Pasteur/Projects/RNA-seq/data/transcriptomics/imodulons/IMODULONS-SUMMARY-TRNs.tsv.gz")

