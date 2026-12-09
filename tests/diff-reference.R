# The goal of this script is to say what changed when tests/run-tests.R reports a reference table as CHANGED, which
# tells you only that it did. It reads the tables the last run left in tests/out/ and the committed references, and for
# every column that differs reports how many rows, whether the values are numerically equal (a formatting difference
# rather than a different result), how far apart they are, and a couple of examples.
#
# Run it from the repository root after a run of tests/run-tests.R, with no argument for every reference table or with
# the names of the ones to look at:
#   Rscript tests/diff-reference.R
#   Rscript tests/diff-reference.R growth-systems.tsv homolog-pairs.tsv
#
# Nothing is written. It needs no mock data and does not source utilities.R, so it can be run from a copy of the file.

remove(list = ls())

suppressMessages(library(tidyverse))

out_dir = "tests/out/"
reference_dir = "tests/reference/"

reference_tables = c(   # as tests/run-tests.R lists them
  "tu-correlation-options.tsv"   = "tables/main-02fghi-correlation-options.tsv",
  "tu-system-median.tsv"         = "tables/suppl-02d-system-median.tsv",
  "im-regulator-review.tsv"      = "tables/review-imodulons-regulator-candidates.tsv",
  "im-island-options.tsv"        = "tables/suppl-12-island-correlation-options.tsv",
  "fig4-regulator-review.tsv"    = "tables/review-regulator-candidates.tsv",
  "fig4-correlation-options.tsv" = "tables/main-04bcd-correlation-options.tsv",
  "homolog-pairs.tsv"            = "tables/suppl-16-homologs.xlsx#homolog_pairs",
  "growth-systems.tsv"           = "tables/suppl-08-growth.xlsx#growth")

read_output = function(path){
  parts = str_split(path, "#")[[1]]
  x = if (length(parts) == 2) readxl::read_excel(paste0(out_dir, parts[1]), sheet = parts[2])
      else read_tsv(paste0(out_dir, parts[1]), show_col_types = FALSE)
  as.data.frame(x %>% mutate(across(everything(), ~ na_if(as.character(.x), ""))) %>% arrange(across(everything())))
}

numeric_summary = function(a, b){
  # the two columns as numbers, when both are: how far apart, and whether they are the same number written differently
  na = suppressWarnings(as.numeric(a)); nb = suppressWarnings(as.numeric(b))
  if (all(is.na(na) == is.na(a)) && all(is.na(nb) == is.na(b)) && (any(!is.na(na)) || any(!is.na(nb)))){
    both = !is.na(na) & !is.na(nb)
    if (!any(both)) return("numeric, no row with both values")
    d = abs(na[both] - nb[both])
    sprintf("numeric: max abs diff %.3g, median %.3g, largest relative %.3g%s", max(d), median(d),
            max(d / pmax(abs(na[both]), abs(nb[both]), .Machine$double.eps)),
            if (max(d) == 0) " (the same numbers, written differently)" else "")
  } else "text"
}

wanted = commandArgs(trailingOnly = TRUE)
if (length(wanted) == 0) wanted = names(reference_tables)
unknown = setdiff(wanted, names(reference_tables))
if (length(unknown) > 0) stop("no such reference table: ", paste(unknown, collapse = ", "))

for (n in wanted){
  cat(sprintf("\n--- %s  (%s)\n", n, reference_tables[[n]]))
  ref_file = paste0(reference_dir, n)
  out_file = paste0(out_dir, str_remove(reference_tables[[n]], "#.*"))
  if (!file.exists(out_file)) { cat("    not in tests/out: run that block of tests/run-tests.R first\n"); next }
  if (!file.exists(ref_file)) { cat("    no committed reference\n"); next }

  out = read_output(reference_tables[[n]])
  ref = as.data.frame(read_tsv(ref_file, col_types = cols(.default = "c")))

  if (!identical(names(out), names(ref))){
    cat("    columns differ\n")
    cat("      only in the reference: ", paste(setdiff(names(ref), names(out)), collapse = ", "), "\n", sep = "")
    cat("      only in the output   : ", paste(setdiff(names(out), names(ref)), collapse = ", "), "\n", sep = "")
    next
  }
  if (nrow(out) != nrow(ref)){
    cat(sprintf("    %d rows in the reference, %d in the output: the rows themselves differ, not only values\n",
                nrow(ref), nrow(out)))
    next
  }

  changed = 0
  for (cl in names(ref)){
    a = ref[[cl]]; b = out[[cl]]
    rows = which((a != b) | xor(is.na(a), is.na(b)))
    if (length(rows) == 0) next
    changed = changed + 1
    cat(sprintf("    %-28s %5d of %d rows   %s\n", cl, length(rows), nrow(ref), numeric_summary(a, b)))
    for (i in head(rows, 2)) cat(sprintf("        row %d: reference %s -> output %s\n", i, a[i], b[i]))
  }
  if (changed == 0) cat("    identical\n")
}

cat("\nR", paste(R.version$major, R.version$minor, sep = "."), "| ")
cat(paste(sapply(c("dplyr", "tidyr", "readr", "readxl", "writexl", "matrixStats", "scales"),
                 function(p) paste0(p, " ", tryCatch(as.character(packageVersion(p)), error = function(e) "absent"))),
          collapse = " | "), "\n")
