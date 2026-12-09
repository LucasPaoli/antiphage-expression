# The goal of this script is to compare the tables 01-data-preprocessing/from-counts rebuilt against the published copies, so
# that a rebuild that does not reproduce the paper is reported rather than quietly drawn.
#
# The pipeline rebuilds its own inputs from the featureCounts summaries and the compendia (deposit/README.md), which is what
# lets a clone reproduce the figures without them. The cost is that the numbers then depend on the reader's DESeq2 and R
# versions, so this script answers the one question that matters: are the rebuilt tables the published ones?
#
# Measured on R 4.6 with DESeq2 newer than the paper's: every row of E.COLI-SUMMARY-DESEQ2.tsv.gz matched, the median
# absolute difference in log2FoldChange was 1.7e-14, the largest 3.7e-05, and none of the 1,257,409 differential
# expression calls changed. Almost every row differs in its last digits, which is what two machines do with the same
# arithmetic; median_abs_diff and the calls, not rows_differing, are what say the rebuild reproduces the paper.
#
# IMODULONS-SUMMARY-TRNs.tsv.gz is identical on all 19,169 rows, and IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz on every one
# of its gene and iModulon pairs.
#
# One difference is expected and is not drift:
#   - IMODULONS-SUMMARY-GFFs.tsv.gz: 14 coordinates of 56,909 (4 starts, 10 ends), every one of them in ecoli. The
#     published table matched a
#     compendium id against the pool of all eleven compendia and deduplicated on the id alone, where from-counts/03 asks
#     whether the id is in that species' compendium, so a few features are diverted to another species' id and leave a
#     different feature to win. The rebuilt coordinates are the correct ones.
#
# Anything else is worth looking into before trusting a figure.
#
# Inputs: the rebuilt tables in preprocessing_dir and the published ones under data_root (whichever of the pairs exist)
# Output: this report on stdout. A pair whose files are not both there is named and skipped.

remove(list = ls())

# Libraries -----

library(tidyverse)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths and the DE thresholds

# One row per table from-counts/ rebuilds: where the published copy is, what identifies a row, and what to compare.
# The iModulons tables are found the way every script finds them (imodulons_table, rebuilt = FALSE: never the rebuild).
comparisons = list(
  list(name = "E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz",
       published = paste0(data_root, "transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz"),
       keys = c("reference", "Geneid", "run_accession"), values = c("counts", "rank_percent", "clr")),
  list(name = "E.COLI-SUMMARY-DESEQ2.tsv.gz",
       published = paste0(data_root, "transcriptomics/ecoli/E.COLI-SUMMARY-DESEQ2.tsv.gz"),
       keys = c("reference", "Geneid", "condition_1", "condition_2"), values = c("log2FoldChange", "padj")),
  list(name = "IMODULONS-SUMMARY-GFFs.tsv.gz",
       published = imodulons_table("IMODULONS-SUMMARY-GFFs.tsv.gz", rebuilt = FALSE),
       keys = c("reference", "im_gene_id"), values = c("start", "end", "strand")),
  # The membership table keeps one row per gene and iModulon, so every column is a key and the row counts are the
  # whole comparison: a pair in one copy and not in the other is the only way the two can differ
  list(name = "IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz",
       published = imodulons_table("IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz", rebuilt = FALSE),
       keys = c("reference", "iModulon", "Geneim"), values = character(0)),
  list(name = "IMODULONS-SUMMARY-TRNs.tsv.gz",
       published = imodulons_table("IMODULONS-SUMMARY-TRNs.tsv.gz", rebuilt = FALSE),
       keys = c("reference", "im_gene_id"), values = "regulator"))

compare_values = function(joined, column){
  # the same column from both copies: how far apart they are, numerically or as text, and on how many rows at all. A
  # max_abs_diff with a median of 0 is a few rows that differ and not a shifted column, so rows_differing is what says
  # which of the two it is
  a = joined[[paste0(column, ".pub")]]; b = joined[[paste0(column, ".new")]]
  both = !is.na(a) & !is.na(b)
  differing = sum((a != b)[both], na.rm = TRUE) + sum(xor(is.na(a), is.na(b)))
  if (is.numeric(a) && is.numeric(b))
    tibble(column, rows = sum(both), rows_differing = differing,
           max_abs_diff = if (any(both)) max(abs(a[both] - b[both])) else NA,
           median_abs_diff = if (any(both)) median(abs(a[both] - b[both])) else NA,
           correlation = if (sum(both) > 1 && sd(a[both]) > 0) cor(a[both], b[both]) else NA_real_,
           share_identical = NA_real_)
  else
    tibble(column, rows = sum(both), rows_differing = differing, max_abs_diff = NA_real_, median_abs_diff = NA_real_,
           correlation = NA_real_, share_identical = if (any(both)) mean(a[both] == b[both]) else NA_real_)
}

show_examples = function(joined, keys, column, n = 3){
  # the rows a column actually differs on, named by their keys: a difference of a few kilobases in a coordinate is a
  # gene matched to another annotated feature, which only the gene's own name can identify
  a = joined[[paste0(column, ".pub")]]; b = joined[[paste0(column, ".new")]]
  rows = which((a != b) | xor(is.na(a), is.na(b)))
  if (length(rows) == 0) return(invisible(NULL))
  cat(sprintf("    %s differs on %d of %d rows; the first %d:\n", column, length(rows), length(a),
              min(n, length(rows))))
  for (i in head(rows, n))
    cat(sprintf("      %s | published %s | rebuilt %s\n",
                paste(sapply(keys, function(k) paste0(k, " ", joined[[k]][i])), collapse = ", "), a[i], b[i]))
}

# Compare each pair -----

for (cmp in comparisons) {
  rebuilt = paste0(preprocessing_dir, cmp$name)
  cat(sprintf("\n--- %s\n", cmp$name))
  if (!file.exists(rebuilt)) { cat("    not rebuilt on this machine: ", rebuilt, "\n", sep = ""); next }
  if (!file.exists(cmp$published)) { cat("    no published copy to compare with: ", cmp$published, "\n", sep = ""); next }

  columns = c(cmp$keys, cmp$values)
  pub = read_tsv(cmp$published, col_select = any_of(columns), show_col_types = FALSE)
  new = read_tsv(rebuilt, col_select = any_of(columns), show_col_types = FALSE)
  shared_values = intersect(intersect(names(pub), names(new)), cmp$values)
  missing = setdiff(cmp$keys, intersect(names(pub), names(new)))
  if (length(missing) > 0) {
    # every column of each file and not the selected ones, since the column that is missing is the point
    cat("    the two copies share no key column: ", paste(missing, collapse = ", "), "\n", sep = "")
    columns_of = function(f) paste(names(read_tsv(f, n_max = 0, show_col_types = FALSE)), collapse = ", ")
    cat("      published: ", columns_of(cmp$published), "\n", sep = "")
    cat("      rebuilt  : ", columns_of(rebuilt), "\n", sep = "")
    next
  }

  joined = inner_join(pub, new, by = cmp$keys, suffix = c(".pub", ".new"))
  cat(sprintf("    rows: published %d, rebuilt %d, matched %d (only published %d, only rebuilt %d)\n",
              nrow(pub), nrow(new), nrow(joined), nrow(pub) - nrow(joined), nrow(new) - nrow(joined)))
  if (nrow(joined) == 0) {
    # the usual cause: the two copies name or orient the rows differently, which is not drift but a format difference
    cat("    no row matched on ", paste(cmp$keys, collapse = " + "), ": the copies are keyed differently\n", sep = "")
    print(head(distinct(pub, across(all_of(cmp$keys))), 3)); print(head(distinct(new, across(all_of(cmp$keys))), 3))
    next
  }
  map_dfr(shared_values, ~ compare_values(joined, .x)) %>% print(width = 200)

  # A difference too large to be the last digit of a double is a different value, so name the rows it is on
  for (cl in shared_values)
    if (!is.numeric(joined[[paste0(cl, ".pub")]]) || max(abs(joined[[paste0(cl, ".pub")]] - joined[[paste0(cl, ".new")]]),
                                                         na.rm = TRUE) > 1e-6)
      show_examples(joined, cmp$keys, cl)

  # The calls the figures are drawn from, which is what a difference in log2FoldChange or padj would have to change
  # before it mattered (de_padj_threshold and de_log2fc_threshold: 00-utilities)
  if (all(c("log2FoldChange", "padj") %in% shared_values)) {
    de = function(l, p) !is.na(p) & p <= de_padj_threshold & !is.na(l) & abs(l) >= de_log2fc_threshold
    pub_calls = de(joined$log2FoldChange.pub, joined$padj.pub)
    new_calls = de(joined$log2FoldChange.new, joined$padj.new)
    cat(sprintf("    differential expression calls: published %d, rebuilt %d, disagreeing %d (%.4f%%)\n",
                sum(pub_calls), sum(new_calls), sum(pub_calls != new_calls), 100 * mean(pub_calls != new_calls)))
  }
}

cat("\nThe rebuilt tables are in ", preprocessing_dir, "\n", sep = "")
