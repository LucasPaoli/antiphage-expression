#!/usr/bin/env R

library(tidyverse)

args = commandArgs(trailingOnly = TRUE)

output = args[1]
files = args[2:length(args)]

print(paste0("Processing ", length(files), " files..."))

res = NULL

for (f in files){
    tmp = read_tsv(f, skip = 1)
    # rename the sample column to the SRR/ERR accession
    names(tmp)[7] = gsub(".*\\/|-vs-.*", "", names(tmp)[7])
    db = gsub(".*\\/|.*-vs-|.featurecounts.out$", "", f)
    tmp = tmp %>% gather(key = run_accession, value = counts, -c(Geneid, Chr, Start, End, Strand, Length)) %>% mutate(reference = db, .before = 1)
    res = rbind(res, tmp)
}


res %>% write_tsv(output)
