# Smoke tests of the revision scripts on small test data (tests/data, tests/sheets): each script runs with its inputs
# redirected to the test data (line substitutions on the script text, see run()), Google Sheets read from
# tests/sheets/<sheet id>/<tab>.tsv instead of Drive, and outputs written to tests/out/ (not tracked). A block reports
# "ok" for each script that runs to the end; a few blocks also compare their tables with earlier reference outputs.
#
# Usage, from anywhere: Rscript tests/run-tests.R [blocks]   (no block: all, in dependency order)
# TEST_DISPLAY_SAMPLES=runs Rscript tests/run-tests.R: the same with the figures drawn across runs (display_samples)
# Blocks: paper pre qc tu growth qs sos sigma proxies mge gs hns salt fig3 cbass im fig2 fig4 homologs stats
# roots checks that the Python steps resolve the same folders as the R ones; stats comes last: it reads the tables
# the other blocks wrote and recomputes the numbers of the Results from them
# The test data are synthetic (two or three mock strains), except the TF reporter tables (tests/data/tf-reporter), which
# are the measured data (but tf_expression.tsv: synthetic DESeq2 values, the DESeq2 table is not in the tests); they test
# that the code runs and draws, not the results.

script_path = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
TESTS = paste0(dirname(normalizePath(script_path)), "/")   # this folder
REPO = paste0(dirname(dirname(normalizePath(script_path))), "/")
DATA = paste0(TESTS, "data/")
all_blocks = c("counts", "pre", "qc", "tu", "growth", "qs", "sos", "sigma", "proxies", "mge", "gs", "hns", "salt", "fig3", "cbass", "im", "fig2", "fig4", "homologs", "st1", "roots", "paths", "writes", "stats")

# run(script, subs): evaluates a revision script with line substitutions (regex on whole lines) and googlesheets4 mocked
# to tsv files in sheets_dir/<ss>/<tab>.tsv
sheets_dir = paste0(TESTS, "sheets/")
assignInNamespace("sheet_write", function(data, ss, sheet) { d = file.path(paste0(TESTS, "out/sheets"), ss); dir.create(d, FALSE, TRUE); readr::write_tsv(data, file.path(d, paste0(sheet, ".tsv"))) }, ns = "googlesheets4")
assignInNamespace("read_sheet", function(ss, sheet = NULL, col_types = NULL, ...) readr::read_tsv(file.path(sheets_dir, ss, paste0(sheet, ".tsv")), col_types = if (identical(col_types, "c")) readr::cols(.default = "c") else NULL, show_col_types = FALSE), ns = "googlesheets4")
assignInNamespace("gs4_get", function(ss) list(name = ss), ns = "googlesheets4")
run = function(script, subs = character()){
  subs = setNames(gsub("%DATA%", DATA, subs, fixed = TRUE), names(subs))
  code = readLines(script)
  for (pat in names(subs)){
    hit = grepl(pat, code)
    if (!any(hit)) stop("no line matches ", pat)
    code[hit] = subs[[pat]]
  }
  code = code[!grepl("^remove\\(list = ls\\(\\)\\)", code)]
  if (any(grepl("\\bView\\(", code))) stop("View() needs an interactive session (fails under Rscript / run-all.R): print instead")
  if (!any(grepl("saveRDS\\(", code))) return(eval(parse(text = code), envir = new.env(parent = globalenv())))
  # Scripts that save panels run in the global environment, as under Rscript / run-all.R: a panel that needs a variable
  # of its script then fails their fresh-session check (in a local environment, the environment is saved with the panel)
  kept = mget(ls(globalenv(), all.names = TRUE), envir = globalenv())
  on.exit({ rm(list = setdiff(ls(globalenv(), all.names = TRUE), names(kept)), envir = globalenv()); list2env(kept, globalenv()) })
  eval(parse(text = code), envir = globalenv())
}

suppressMessages(library(tidyverse))
V = REPO; O = paste0(TESTS, "out/"); dir.create(O, showWarnings = FALSE)
for (d in c("gs", "im", "tu", "results", "rev/01-data-preprocessing/results")) dir.create(paste0(O, d), showWarnings = FALSE, recursive = TRUE)
U = paste0(V, "00-utilities/utilities.R")
util = function(dirs){
  dirs = c(list(output_root = O), dirs)   # every block writes to the one results tree (tables_dir, panels_dir, qc_dir)
  # substitution of the utilities source line by a copy with mock directories
  code = readLines(U)
  if (Sys.getenv("TEST_DISPLAY_SAMPLES") != "") dirs$display_samples = Sys.getenv("TEST_DISPLAY_SAMPLES")   # e.g. runs: the figures as the preprint
  # A value wrapped in I() is written as it is, so that a mock can replace a vector (the species dictionaries) and not
  # only a path; everything else is quoted as the string it is
  for (n in names(dirs)) { hit = grepl(paste0("^", n, " = "), code); if (!any(hit)) stop(n)
    code[hit] = if (inherits(dirs[[n]], "AsIs")) sprintf('%s = %s', n, dirs[[n]]) else sprintf('%s = "%s"', n, dirs[[n]]) }
  code[grepl("^utilities_dir = ", code)] = sprintf('utilities_dir = "%s/"', dirname(U))   # the function files of 00-utilities
  f = tempfile(fileext = ".R"); writeLines(code, f)
  c("^source\\(.*00-utilities/utilities.R" = sprintf('source("%s")', f))
}
try1 = function(f, subs) cat("==>", f, ":", tryCatch({ run(paste0(V, f), subs); "ok" }, error = function(e) conditionMessage(e)), "\n")
args = commandArgs(TRUE)
run_start = Sys.time()   # the reference check reads only the outputs written by this run
args = setdiff(args, "--update-reference")
if (length(args) == 0) args = all_blocks
R = paste0(O, "rev/")
blocks = list()
blocks[["growth"]] = function(){
  M = paste0(DATA, "growth/"); u = util(list(preprocessing_dir = M, data_dir = M, revisions_dir = R))
  try1("05-marker-vignettes/growth/0-prep-growth.R", u); try1("05-marker-vignettes/growth/figure-growth.R", u)
}
blocks[["qs"]] = function(){
  M = paste0(DATA, "growth/"); u = util(list(preprocessing_dir = M, data_dir = M, revisions_dir = R))
  try1("05-marker-vignettes/qs/0-prep-qs.R", c(u, '"PA1432"' = '  "paeruginosa",   "PA0010",     "lasI",', '"PA3476"' = '  "paeruginosa",   "PA0011",     "rhlI",'))
  try1("05-marker-vignettes/qs/figure-qs.R", u)
}
blocks[["sos"]] = function(){
  M = paste0(DATA, "sos/"); E = paste0(M, "experiment/")   # E: the SOS induction experiment (two mock strains, S2 with a second, shorter lexA, also in GENE-GC)
  u = util(list(preprocessing_dir = M, data_dir = paste0(DATA, "gs/imodulons/"), revisions_dir = R, sos_dir = E, genome_dir = paste0(E, "genomes/"),
                sos_clr_table = paste0(O, "E.COLI-SOS-CLR.tsv.gz"), sos_deseq2_table = paste0(O, "E.COLI-SOS-DESEQ2.tsv.gz"), sos_qc_table = paste0(O, "qc-sos-sequencing.tsv")))
  try1("01-data-preprocessing/04-sos-experiment.R", u)
  try1("05-marker-vignettes/sos/figure-sos-qc.R", u)
  try1("05-marker-vignettes/sos/0-prep-sos.R", u)
  try1("05-marker-vignettes/sos/figure-sos.R", u)
}
blocks[["sigma"]] = function(){
  D = paste0(DATA, "gs/"); u = util(list(preprocessing_dir = paste0(D, "pre/"), data_dir = paste0(D, "imodulons/"), revisions_dir = R))
  try1("05-marker-vignettes/sigma-factors/0-prep-sigma-factors.R", c(u, "^regulondb_tus = " = sprintf('regulondb_tus = "%sregulondb/TuPromOperonTFSet-v13.tsv"', D),
    "^genesets_file = " = sprintf('genesets_file = "%sgene-sets-sigma.xlsx"', D),
    "^sigma_table = sigma_imodulons" = 'sigma_imodulons = tibble(genome = c("ecoli", "paeruginosa", "paeruginosa"), set_name = c("Fur", "RpoS-1", "RpoN"), sigma_factor = c("RpoS", "RpoS", "RpoN")); sigma_table = sigma_imodulons %>% left_join(genesets %>% select(genome, set_name, set_id, n_genes), by = c("genome", "set_name"))'))
  try1("05-marker-vignettes/sigma-factors/figure-sigma-factors.R", u)
}
blocks[["mge"]] = function(){
  M = paste0(DATA, "mge/"); u = util(list(preprocessing_dir = M, data_dir = M, revisions_dir = R, genome_dir = paste0(M, "genomes/"), imodulons_genome_dir = paste0(M, "imgenomes/")))
  try1("05-marker-vignettes/mge/0-prep-mge.R", u)
  try1("05-marker-vignettes/mge/figure-mge.R", u)
}
VAR = c("^source\\(\"/PATH/TO/PROJECT/scripts/ecoli/resources/variables.R\"\\)" = 'source("%DATA%variables.R")')
blocks[["cbass"]] = function(){
  u = util(list(preprocessing_dir = paste0(DATA, "cbass/"), revisions_dir = R))
  try1("02-transcriptional-units/cbass-locus/04-check-cbass-correlations.R", c(u, "^transcripto_table = " = 'transcripto_table = "%DATA%cbass/transcripto-runs.tsv.gz"',
    "^pair_correlations_table = " = 'pair_correlations_table = "%DATA%cbass/pairs.tsv.gz"'))
  try1("02-transcriptional-units/cbass-locus/03-suppl-figure-3b-cbass-pairs.R", c(u, "scico::scale_fill_scico" = '      scale_fill_gradient2(guide = "none", limits = c(-1, 1)) +',
    '^outlier_condition = c\\(medium = "M7"' = 'outlier_condition = c(medium = "M6", phase = "ON")', '^excluded_run = ' = 'excluded_run = "B15-M6-R2-ON"'))   # the mock has no M7
}
blocks[["im"]] = function(){
  M = paste0(DATA, "im/"); u = util(list(data_dir = M, revisions_dir = R, suppl_table_1_ss = "islands", gene_gc_table = paste0(M, "GENE-GC.tsv.gz"),
                                         imodulons_genome_dir = paste0(M, "imgenomes/")))
  try1("04-imodulons/0-prep-imodulons.R", c(u, "^transcripto_table = " = sprintf('transcripto_table = "%sIMODULONS-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz"', M)))
  try1("04-imodulons/figure-imodulons.R", c(u,
    "^expression = read_tsv" = sprintf('expression = read_tsv("%sIMODULONS-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz")', M),
    "^assertthat::assert_that\\(all\\(names\\(sp_names\\)" = "# mock: 2 species only"))
  try1("04-imodulons/figure-imodulons-global-local.R", u)
  try1("04-imodulons/figure-1-imodulons-genomes.R", c(u))   # mock contig Sheet and geNomad proviruses
  x = paste0(O, "tables/main-02de-imodulons-correlations.xlsx")
  for (t in readxl::excel_sheets(x)) { a = readxl::read_excel(x, t); f = paste0(sheets_dir, "imodulons/", t, ".tsv"); if (!file.exists(f)) next; b = read_tsv(f, show_col_types = F)
    num = intersect(names(a)[sapply(a, is.numeric)], names(b)); cat("  04", t, nrow(a), nrow(b), "same as before:", isTRUE(all.equal(as.data.frame(a)[num], as.data.frame(b)[num], tolerance = 1e-10)), "\n") }
}
blocks[["gs"]] = function(){
  D = paste0(DATA, "gs/"); u = util(list(preprocessing_dir = paste0(D, "pre/"), data_dir = paste0(D, "imodulons/"), revisions_dir = R))
  G = paste0(O, "tables/GENE-SETS.xlsx")
  try1("03-gene-sets/0-prep-gene-sets.R", c(u, "^transcripto_table = " = sprintf('transcripto_table = "%stranscripto.tsv.gz"', D),
    "^regulondb_tus = " = sprintf('regulondb_tus = "%sregulondb/TuPromOperonTFSet-v13.tsv"', D), "^genesets_file = " = sprintf('genesets_file = "%s"', G)))
  try1("03-gene-sets/figure-gene-sets.R", c(u, "^genesets_file = " = sprintf('genesets_file = "%s"', G)))
  a = readxl::read_excel(G, "system_sets"); cat("  05 options:", paste(count(a, samples, method)$n, collapse = " "), "\n")
  a = a %>% filter(method == "pearson", (dataset == "Picard-T" & samples == "conditions") | (dataset == "iModulons" & samples == "samples" & centring == "uncentred"))   # the option of the reference
  b = read_tsv(paste0(sheets_dir, "genesets3/system_sets.tsv"), show_col_types = F)
  j = inner_join(a, b, by = c("dataset", "genome", "defense_system", "set_id", "adjustment"))
  cat("  05 system_sets rows", nrow(a), nrow(b), "matched", nrow(j), "; same corr (non-GC sets):", isTRUE(all.equal(j$corr.x[j$set_id >= 0], j$corr.y[j$set_id >= 0], tolerance = 1e-6)), "\n")
}
blocks[["proxies"]] = function(){   # reads the markers written by the growth, qs, sos and sigma blocks
  M = paste0(DATA, "growth/"); u = util(list(preprocessing_dir = M, data_dir = M, revisions_dir = R))
  try1("05-marker-vignettes/proxies/0-prep-proxies.R", u); try1("05-marker-vignettes/proxies/figure-proxies.R", u)
}
blocks[["hns"]] = function(){
  M = paste0(DATA, "hns/"); u = util(list(preprocessing_dir = M, data_dir = M, genome_dir = paste0(M, "genomes/"), revisions_dir = R, suppl_table_1_ss = "hnsdef"))
  H = paste0(O, "main-03ilm-hns-knockouts.xlsx")
  try1("06-at-rich-silencing/hns-knockouts/0-prep-hns.R", c(u, "^imodulons_dir = " = sprintf('imodulons_dir = "%s"', M), "^hns_file = " = sprintf('hns_file = "%s"', H)))
  try1("06-at-rich-silencing/hns-knockouts/figure-hns.R", c(u, "^hns_file = " = sprintf('hns_file = "%s"', H),
    "^genesets_file = " = sprintf('genesets_file = "%stables/GENE-SETS.xlsx"', O)))
}
blocks[["salt"]] = function(){
  M = paste0(DATA, "salt/"); u = util(list(preprocessing_dir = M, data_dir = paste0(M, "imodulons/"), revisions_dir = R))
  S = paste0(O, "main-03jn-salt.xlsx")
  try1("06-at-rich-silencing/salt/0-prep-salt-vignettes.R", c(u,
    "^transcripto_table = " = sprintf('transcripto_table = "%stranscripto.tsv.gz"', M),
    "^curation = " = sprintf('curation = read_tsv("%scuration.tsv", show_col_types = FALSE) %%>%%', M),
    "^hns_file = " = sprintf('hns_file = "%smain-03ilm-hns-knockouts.xlsx"', O), "^vignettes_file = " = sprintf('vignettes_file = "%s"', S),
    "^min_set_size = " = 'salt_contrasts = salt_contrasts %>% filter(contrast == "M9 glucose + AA, NaCl vs none"); salt_series = salt_series %>% filter(FALSE); min_set_size = 3',
    "^salt_profiles = bind_rows" = 'salt_profiles = tibble(reference = character(), contrast = character(), run_accession = character(), nacl_percent = numeric(), profile = character(), clr = numeric(), defense_type = character()); if (FALSE) bind_rows(salt_profiles) %>%'))
  tabs = setNames(lapply(readxl::excel_sheets(S), function(x) readxl::read_excel(S, x)), readxl::excel_sheets(S))
  tabs$salt_series_profiles = expand_grid(reference = "streptomyces", contrast = "MSG, NaCl series", run_accession = paste0("r", 1:6), profile = c("RM", "salt-responsive genes")) %>%
    mutate(nacl_percent = rep(c(1, 1, 3, 3, 7, 7), each = 2), clr = rnorm(n()), defense_type = ifelse(profile == "RM", "RM", NA))
  writexl::write_xlsx(tabs, S)
  try1("06-at-rich-silencing/salt/figure-salt-vignettes.R", c(u, "^vignettes_file = " = sprintf('vignettes_file = "%s"', S),
    "^genesets_file = " = sprintf('genesets_file = "%stables/GENE-SETS.xlsx"', O)))
}
blocks[["counts"]] = function(){
  # the three table builders of 01-data-preprocessing/from-counts, on the mock counts of the pre block. They write the tables
  # the rest of the pipeline reads, so preprocessing_dir goes to a folder of this block alone: shared, the mocks would
  # become the picardt_runs_table of every later block (paper_table, 00-utilities).
  D = paste0(DATA, "pre/")
  P = paste0(O, "from-counts/")
  try1("01-data-preprocessing/from-counts/01-process-transcripto.R",
       c(util(list(revisions_dir = R, preprocessing_dir = P, picardt_counts_table = paste0(D, "transcripto-counts.tsv.gz"))),
         "^vst_nsub = " = "vst_nsub = 200"))   # mock: 300 genes, so the dispersions cannot be fitted on 4000
  IM = paste0(DATA, "im/")
  try1("01-data-preprocessing/from-counts/03-process-imodulons-tables.R",
       c(util(list(revisions_dir = R, preprocessing_dir = P, data_dir = IM, imodulons_genome_dir = paste0(IM, "imgenomes/"))),
         # mock: the two species the fixtures hold, with the dataset folder and the assembly the real dictionaries give
         "^species = names" = 'species = c("ecoli", "paeruginosa")'))
  on.exit({
    # The rebuilt tables stand in for the published ones everywhere (paper_table and imodulons_table prefer
    # preprocessing_dir), so they have to carry the same columns in the same shape. preprocessing_dir is a folder of
    # this block alone, which is right but means nothing else here would notice a renamed or reshaped column: from-counts/03
    # once wrote the membership table collapsed, with the gene in im_gene_id, where four scripts read one iModulon per
    # row out of Geneim.
    same = 0
    for (n in c("IMODULONS-SUMMARY-GFFs.tsv.gz", "IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz", "IMODULONS-SUMMARY-TRNs.tsv.gz")){
      if (!file.exists(paste0(P, n))) { cat("  ", n, ": not rebuilt\n", sep = ""); next }
      a = names(read_tsv(paste0(IM, n), n_max = 0, show_col_types = FALSE))
      b = names(read_tsv(paste0(P, n), n_max = 0, show_col_types = FALSE))
      if (all(a %in% b)) same = same + 1   # extra columns are fine, a missing one is not: the readers select by name
      else cat(sprintf("  %s IS MISSING COLUMNS %s (published %s | rebuilt %s)\n", n,
                       paste(setdiff(a, b), collapse = ", "), paste(a, collapse = ", "), paste(b, collapse = ", ")))
    }
    cat("  rebuilt tables:", same, "of 3 with the columns of the published ones",
        if (same == 3) "(ok)\n" else "\n")
    # and one iModulon per row, which is what as.integer(iModulon) in the four readers needs
    if (file.exists(paste0(P, "IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz"))){
      m = read_tsv(paste0(P, "IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz"), show_col_types = FALSE)
      # one iModulon per row: a collapsed "0;3" is not an integer, which is what the four readers parse it as. The
      # contents of the mock compendia and of the mock published table are not the same genes, so only the shape is
      # checked here, not the rows.
      bad = sum(is.na(suppressWarnings(as.integer(m$iModulon))))
      cat("  membership:", nrow(m), "rows,", bad, "whose iModulon is not an integer", if (bad == 0) "(ok)\n" else "\n")
    }
  }, add = TRUE)

  try1("01-data-preprocessing/from-counts/02-process-deseq2.R",
       c(util(list(revisions_dir = R, preprocessing_dir = P, picardt_runs_table = paste0(D, "paper-runs.tsv.gz"))),
         "^curation = " = sprintf('curation = read_tsv("%scuration.tsv", show_col_types = FALSE) %%>%%', D)))
}
blocks[["pre"]] = function(){
  # the condition and run tables, from the mock runs of the TU block (outputs in tests/out/pre, compared with the mock tables)
  D = paste0(DATA, "tu/"); P = paste0(O, "pre/"); dir.create(P, showWarnings = FALSE); u = util(list(preprocessing_dir = D, revisions_dir = R))
  try1("01-data-preprocessing/01-picardt-correlations.R", c(u, "^transcripto_table = " = sprintf('transcripto_table = "%stranscripto.tsv.gz"', D),
    "^output_dir = " = sprintf('output_dir = "%s"', P),   # the large tables: preprocessing_dir here is the fixtures
    "^curation = " = sprintf('curation = read_tsv("%scuration.tsv", show_col_types = FALSE) %%>%%', D),
    "condition = picardt_condition\\(run_accession, reference\\)," = '  mutate(condition = str_remove(run_accession, "-R[^-]+"),',   # mock run names: no strain codes
    "^assertthat::assert_that\\(all\\(expression" = "invisible(NULL)"))
  # picardt_condition: a run reassigned by the curation becomes a replicate of its medium and phase in its strain
  local({ source(sub('^source\\("(.*)"\\)$', "\\1", u[[1]]), local = TRUE)
          x = picardt_condition(c("B11-M6-R3-ON", "B15-M6-R1-ON", "B10-M5-R3-Expo"), c("NILS08", "NILS08", "NILS04"))
          cat("  picardt_condition:", paste(x, collapse = " "), ifelse(identical(x, c("B15-M6-ON", "B15-M6-ON", "B14-M5-Expo")), "(ok)", "(WRONG)"), "\n") })
  a = read_tsv(paste0(D, "E.COLI-PICARDT-CONDITION-CLR.tsv.gz"), show_col_types = F); b = read_tsv(paste0(P, "E.COLI-PICARDT-CONDITION-CLR.tsv.gz"), show_col_types = F)
  r = read_tsv(paste0(P, "E.COLI-PICARDT-RUN-CLR.tsv.gz"), show_col_types = F)
  cat("  01 conditions:", nrow(a), nrow(b), "same clr:", isTRUE(all.equal(sort(a$clr), sort(b$clr))), "; runs:", nrow(r), n_distinct(r$run_accession), "\n")
  try1("01-data-preprocessing/06-suppl-figure-1-transforms.R", c(u,
    "^runs = read_tsv\\(picardt_runs_table" = sprintf('runs = read_tsv("%spre/transcripto-counts.tsv.gz", show_col_types = FALSE) %%>%%', DATA),
    "^vst_nsub = " = "vst_nsub = 50"))   # mock: 300 genes, few of them above the count DESeq2::vst fits on
}
blocks[["qc"]] = function(){
  # run complexity from mock bedgraphs (6 runs of S1: 2 duplicate-dominated), curation of the TU block
  D = paste0(DATA, "tu/"); u = util(list(revisions_dir = R)); Sys.setenv(REVISIONS_SERVER = paste0(DATA, "qc/")); on.exit(Sys.unsetenv("REVISIONS_SERVER"))
  cat("==> 01-data-preprocessing/00-run-complexity.py :", ifelse(system2(Sys.getenv("REVISIONS_PYTHON", "python3"),
    shQuote(paste0(V, "01-data-preprocessing/00-run-complexity.py")), env = c(paste0("REVISIONS_SERVER=", DATA, "qc/"), paste0("REVISIONS_OUTPUT=", O, "qcpy/")),
    stdout = FALSE) == 0, "ok", "failed"), "\n")
  try1("01-data-preprocessing/00-run-complexity.R", c(u, "^curation = " = sprintf('curation = read_tsv("%scuration.tsv", show_col_types = FALSE) %%>%%', D),
    "condition = picardt_condition\\(run_accession, reference\\)," = '  mutate(condition = str_remove(run_accession, "-R[^-]+"),',   # mock run names: no strain codes
    "^bedgraph_complexity_table = " = sprintf('bedgraph_complexity_table = "%sqcpy/tables/RUN-COMPLEXITY-BEDGRAPHS.tsv"', O)))
  x = read_tsv(paste0(O, "tables/RUN-COMPLEXITY.tsv"), show_col_types = FALSE)
  cat("  00 complexity: runs", nrow(x), "; flagged", sum(x$changed), "(expected 2); top shares", paste(round(x$top_share, 2), collapse = " "), "\n")
}
blocks[["tu"]] = function(){
  # cbass_excluded_run: the example locus of 06 is drawn without one run of its condition, so it names a run of this mock
  D = paste0(DATA, "tu/"); u = util(list(genome_dir = paste0(D, "genomes/"), preprocessing_dir = D, suppl_table_1_ss = "tudef", revisions_dir = R,
                                         cbass_excluded_run = "BS1x1-M1-R2-exp"))
  X = sprintf('defense_tus_file = "%stables/E.COLI-DEFENSE-TUS.xlsx"', O)
  try1("02-transcriptional-units/04-defense-tu-tables.R", c(u, "^results_dir = " = sprintf('results_dir = "%s"', D), "^transcripto_table = " = sprintf('transcripto_table = "%stranscripto.tsv.gz"', D), "^defense_tus_file = " = X))
  try1("02-transcriptional-units/05-defense-tu-correlations.R", c(u, "^results_dir = " = sprintf('results_dir = "%s"', D), "^defense_tus_file = " = X))
  try1("02-transcriptional-units/08-suppl-figure-2d-system-median.R", c(u, "^results_dir = " = sprintf('results_dir = "%s"', D)))
  a = read_tsv(paste0(TESTS, "reference/tu-pairs.tsv.gz"), show_col_types = F) %>% filter(type != "Random gene pairs"); b = read_tsv(paste0(O, "tables/E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz"), show_col_types = F) %>% filter(type != "Random gene pairs")
  cat("  02/05 options:", paste(count(b, samples, method, adjustment)$n, collapse = " "), "\n")
  b = b %>% filter(samples == "conditions", method == "pearson", adjustment == "raw") %>% select(-samples, -method, -adjustment, n_conditions = n_samples)   # the option of the reference
  cat("  02/05 pairs identical to before:", isTRUE(all.equal(as.data.frame(arrange(a, reference, Gene1, Gene2, type)), as.data.frame(arrange(b, reference, Gene1, Gene2, type)), check.attributes = FALSE)), "\n")
  # 06 on a copy where S1_sysX is a CRISPR-Cas system with cas3 on its own TU
  X6 = paste0(O, "tables/defense-tus-cas.xlsx"); sh = map(set_names(readxl::excel_sheets(paste0(O, "tables/E.COLI-DEFENSE-TUS.xlsx"))), ~ readxl::read_excel(paste0(O, "tables/E.COLI-DEFENSE-TUS.xlsx"), .x))
  sh$systems = sh$systems %>% mutate(type = ifelse(sys_id == "S1_sysX", "Cas", type))
  sh$genes = sh$genes %>% mutate(defense_annotation = case_when(Geneid == "S1_001" ~ "cas8e", Geneid == "S1_002" ~ "cse2", Geneid == "S1_003" ~ "cas7", Geneid == "S1_005" ~ "cas3_I", TRUE ~ defense_annotation))
  writexl::write_xlsx(sh, X6)
  read_tsv(paste0(O, "tables/E.COLI-DEFENSE-TU-PAIR-CORRELATIONS.tsv.gz"), show_col_types = F) %>% mutate(type = ifelse(type == "Opposite strands" & Gene1 == "S1_001", "Different TU, same strand", type)) %>% write_tsv(paste0(O, "tables/pairs6.tsv.gz"))
  try1("02-transcriptional-units/06-figure-2hi-defense-tu-correlations.R", c(u, "^within_tu_example = " = 'within_tu_example = c(reference = "S2", defense_annotation = "anno")', "^pair_correlations_table = " = sprintf('pair_correlations_table = "%stables/pairs6.tsv.gz"', O),

    "^defense_tus_file = " = sprintf('defense_tus_file = "%s"', X6)))
}
blocks[["fig3"]] = function(){
  M = paste0(DATA, "fig3/"); u = util(list(data_root = paste0(M, "data/"), revisions_dir = R))
  try1("08-figures/figure-3/figure-3g-deseq2.R", u)
  # mock: the three systems of the default defense fixture stand for the five examples of the figure
  try1("08-figures/figure-3/figure-3abcdef-examples.R", c(util(list(data_root = paste0(M, "data/"), preprocessing_dir = M,
    genome_dir = paste0(M, "genomes/"), revisions_dir = R)),
    '"NILS44-contig_1_RM_Type_II_16"' = '  "a",    "S1",       "S1_sys1",   "M4",         "ON",   "R-M in strain S1",',
    '"NILS08-contig_1_Hna_4"' = '  "c",    "S1",       "S1_sys2",   "M2",         "Expo", "Gabija\nin strain S1",',
    '"ECOR-44-contig_1_Zorya_TypeI_13"' = '  "d",    "S1",       "S1_sys3",   "M7",         "ON",   "Zorya\nin strain S1",',
    '"IAI46-contig_1_PD-T4-3_8"' = '  "e",    "S2",       "S2_sys1",   "M5",         "Expo", "R-M\nin strain S2",',
    '"536-contig_1_Thoeris_II_5"' = '  "f",    "S2",       "S2_sys2",   "M4",         NA,     "Gabija\nin strain S2")'))
}
blocks[["fig2"]] = function(){
  M = paste0(DATA, "fig2/"); u = util(list(preprocessing_dir = M, suppl_table_1_ss = "fig2def", revisions_dir = R))
  u2 = util(list(preprocessing_dir = M, suppl_table_1_ss = "fig2def", suppl_table_2_ss = "fig2lac", revisions_dir = R)); try1("08-figures/figure-2/figure-2adf-picardt-expression.R", u2)
  try1("08-figures/figure-1/figure-1fgh-picardt-genomes.R", c(util(list(genome_dir = paste0(DATA, "tu/genomes/"), revisions_dir = R,
    suppl_table_1_ss = "tudef")),
    "^strains = intersect" = "strains = sort(unique(defenses$reference))"))   # mock: two strains, not the collection
  # the heatmap reads the processed table and the curation itself (every run, passed or not), not the run CLR
  try1("08-figures/figure-1/figure-1j-picardt-heatmap.R",
       c(util(list(preprocessing_dir = M, suppl_table_1_ss = "fig2def", revisions_dir = R)),
         "^curation = " = sprintf('curation = read_tsv("%scuration.tsv", show_col_types = FALSE) %%>%%', M)))
  try1("08-figures/figure-5/figure-5ab-crispr-expression.R", c(util(list(preprocessing_dir = M, genome_dir = paste0(M, "genomes/"),
    suppl_table_1_ss = "crisprdef", revisions_dir = R)),
    # mock: the two strains of the expression table of this block (two columns, as the tribble has since the colours
    # moved to 00-utilities example_strain_colors)
    '"ECOR-46",' = '                          "BW25113",   "M2",',
    '"BW25113",   "M1"' = '                          "S2",   "M1") %>%'))
}
blocks[["fig4"]] = function(){
  TF = paste0(O, "tables/main-04efgh-tf-reporter.xlsx")   # its canonical name, so that print-statistics.R reads it too
  tabs = list.files(paste0(DATA, "tf-reporter"), full.names = TRUE)   # as written by 0-prep-TF-data.R
  writexl::write_xlsx(setNames(lapply(tabs, readr::read_tsv, show_col_types = FALSE), tools::file_path_sans_ext(basename(tabs))), TF)
  D = paste0(DATA, "tu/"); u = util(list(genome_dir = paste0(D, "genomes/"), preprocessing_dir = D, suppl_table_1_ss = "fig4def", revisions_dir = R, tf_reporter_file = TF))
  sub = c(u, "^defense_tus_file = " = sprintf('defense_tus_file = "%stables/E.COLI-DEFENSE-TUS.xlsx"', O),
          "^island_example = " = 'island_example = "S1_I1"')
  try1("07-local-regulation/0-prep-islands.R", sub)
  try1("07-local-regulation/figure-4-islands.R", u)
  try1("07-local-regulation/figure-4-tf-reporter.R", u)
}

blocks[["homologs"]] = function(){
  M = paste0(DATA, "fig2/"); u = util(list(preprocessing_dir = M, genome_dir = M, suppl_table_1_ss = "fig2def", revisions_dir = R))
  try1("07-local-regulation/0-prep-homologs.R", u)
  try1("07-local-regulation/figure-homologs.R", u)
}

# Regression check: key result tables of the mocks against tests/reference/ (written by the run that last changed the
# results on purpose: Rscript tests/run-tests.R --update-reference). A refactor should leave them identical.
reference_tables = c(   # every table is in tables/: one results tree for the whole harness (util)
  "tu-correlation-options.tsv"        = "tables/main-02fghi-correlation-options.tsv",
  "tu-system-median.tsv"              = "tables/suppl-02d-system-median.tsv",
  "im-regulator-review.tsv"           = "tables/review-imodulons-regulator-candidates.tsv",
  "im-island-options.tsv"             = "tables/suppl-12-island-correlation-options.tsv",
  "fig4-regulator-review.tsv"         = "tables/review-regulator-candidates.tsv",
  "fig4-correlation-options.tsv"      = "tables/main-04bcd-correlation-options.tsv",
  "homolog-pairs.tsv"                 = "tables/suppl-16-homologs.xlsx#homolog_pairs",
  "growth-systems.tsv"                = "tables/suppl-08-growth.xlsx#growth")
read_output = function(path){
  parts = str_split(path, "#")[[1]]
  x = if (length(parts) == 2) readxl::read_excel(paste0(O, parts[1]), sheet = parts[2]) else read_tsv(paste0(O, parts[1]), show_col_types = FALSE)
  as.data.frame(x %>% mutate(across(everything(), ~ na_if(as.character(.x), ""))) %>% arrange(across(everything())))
}
check_reference = function(update = FALSE){
  for (n in names(reference_tables)){
    ref = paste0(TESTS, "reference/", n)
    file = paste0(O, str_remove(reference_tables[[n]], "#.*"))
    if (!file.exists(file) || file.mtime(file) < run_start) { cat("  reference", n, ": not written by this run (block not run, or failed)\n"); next }
    out = read_output(reference_tables[[n]])
    if (update || !file.exists(ref)) { write_tsv(out, ref); cat("  reference", n, ": written\n"); next }
    same = isTRUE(all.equal(out, as.data.frame(read_tsv(ref, col_types = cols(.default = "c"))), check.attributes = FALSE))
    cat("  reference", n, ":", ifelse(same, "identical", "CHANGED"), "\n")
  }
}

# Supplementary Table 1 against the inputs it was curated from: the genomad column of the islands tabs against the
# contig overviews, and the structural checks. The localization checks need the genomes, which the test data does not
# carry, so the script skips them and says so
blocks[["st1"]] = function(){
  try1("00-utilities/check-suppl-table-1.R", util(list(suppl_table_1_ss = "st1", revisions_dir = R)))
}
blocks[["roots"]] = function(){
  # Every Python step has to resolve the same output_root and derived_root as the R steps. They used to count parent
  # folders, so moving a script one level deeper changed where it wrote without failing: 01-cbass-figure-tables.py
  # silently wrote into the repository. They now find the repository by its .here marker, and this checks that each one
  # lands where 00-utilities/utilities.R does.
  scripts = list.files(V, pattern = "\\.py$", recursive = TRUE) %>% keep(~ str_detect(.x, "^0[0-9]-")) %>%
    discard(~ str_detect(.x, "/primary-analysis/"))   # the Snakemake pipeline runs on a cluster, not here
  # the folder names R defaults to, read out of utilities.R rather than assumed
  util_code = readLines(file.path(V, "00-utilities/utilities.R"), warn = FALSE)
  r_default = function(variable, env){
    line = str_subset(util_code, paste0("^", variable, " = Sys.getenv\\(.", env))
    str_match(line, 'dirname\\(revisions_dir\\), "/([a-z]+)/"')[1, 2]
  }
  expected = c(OUTPUT_ROOT = r_default("output_root", "REVISIONS_OUTPUT"),
               DERIVED_ROOT = r_default("derived_root", "REVISIONS_DERIVED"))
  cat("  R defaults:", paste(names(expected), expected, sep = " -> ", collapse = ", "), "\n")
  for (s in scripts) {
    code = readLines(file.path(V, s), warn = FALSE)
    hit = str_match(code, '^(OUTPUT_ROOT|DERIVED_ROOT) = .*repository_root\\(\\)\\.parent\\.joinpath\\("([^"]+)"\\)')
    hit = hit[!is.na(hit[, 1]), , drop = FALSE]
    counts_parents = any(str_detect(code, "parents\\[[0-9]+\\]"))
    if (nrow(hit) == 0 && !counts_parents) { cat("==> ", s, " : no output folder of its own (ok)\n", sep = ""); next }
    if (counts_parents) { cat("==> ", s, " : counts parent folders instead of finding .here (WRONG)\n", sep = ""); next }
    bad = hit[hit[, 3] != expected[hit[, 2]], , drop = FALSE]
    cat("==> ", s, " : ", if (nrow(bad) == 0) paste0("ok (", paste(hit[, 2], hit[, 3], sep = " -> ", collapse = ", "), ")")
                          else paste0("(WRONG) ", paste(bad[, 2], bad[, 3], sep = " -> ", collapse = ", ")), "\n", sep = "")
  }
}

blocks[["writes"]] = function(){
  # No script writes into the repository. 02-data-process-imodulons-uncentred.R assigned sources_file twice, once for
  # the per-source checks it writes and once for the curated sheet it reads, and the second won: every run replaced
  # IMODULONS-UNCENTRED-SOURCES.xlsx with a tsv of check results, and the next run could not read its own sources.
  # The one exception is declared: data-manifest.R writes a manifest meant to be committed.
  allowed = "00-utilities/data-manifest.R"
  w = "(write_tsv|write_csv|write_xlsx|writexl::write_xlsx|saveRDS|write_result_tables)"
  writers = c(paste0(w, "\\(.*,\\s*([a-z_0-9]+)\\s*\\)"),   # write_tsv(x, file)
              paste0(w, "\\(\\s*([a-z_0-9]+)\\s*\\)"))      # x %>% write_tsv(file), where the file is the only argument
  scripts = list.files(V, pattern = "\\.R$", recursive = TRUE) %>% keep(~ str_detect(.x, "^0[0-9]-")) %>%
    discard(~ str_detect(.x, "/primary-analysis/"))   # the Snakemake pipeline is documentation, not a step
  problems = 0
  for (s in setdiff(scripts, allowed)) {
    code = readLines(file.path(V, s), warn = FALSE)
    code = code[!str_starts(str_trim(code), "#")]
    in_repo = na.omit(str_match(code, "^([a-z_0-9]+) *= *paste0\\(revisions_dir")[, 2])   # a path inside the clone
    if (length(in_repo) == 0) next
    hits = unlist(map(writers, ~ na.omit(str_match(code, .x)[, 3])))
    hits = c(hits, na.omit(str_match(code, "ggsave\\(([a-z_0-9]+)[,)]")[, 2]))
    bad = intersect(hits, in_repo)
    if (length(bad) > 0) {
      cat("==> ", s, " : writes to ", paste(bad, collapse = ", "), ", which is inside the repository (WRONG)\n", sep = "")
      problems = problems + 1
    }
  }
  cat("  writes:", length(scripts), "scripts,", problems, "writing into the repository\n")

  # And every panel file the registry names is saved to panels_dir. figure-imodulons.R saved panels-imodulons.rds to
  # imodulons_dir, which is tables_dir, so Figure 2 D and E could not be composed while the script that draws them
  # reported ok: the panel was on disk, under the wrong root.
  registry = readLines(file.path(V, "00-utilities/figure-panels.R"), warn = FALSE)
  named = unique(na.omit(str_match(registry, '"(panels-[^"]*\\.rds)"')[, 2]))
  # glued into statements first: a saveRDS call and the path it writes to are often on separate lines
  statements = function(code){
    out = character(); buf = ""
    for (l in code[!str_starts(str_trim(code), "#")]) {
      buf = if (nzchar(buf)) paste(buf, str_trim(l)) else l
      if (str_count(buf, "\\(") <= str_count(buf, "\\)")) { out = c(out, buf); buf = "" }
    }
    if (nzchar(buf)) out = c(out, buf)
    out
  }
  saves = map_dfr(scripts, function(s)
    tibble(script = s, line = statements(readLines(file.path(V, s), warn = FALSE))) %>%
      filter(str_detect(line, "saveRDS\\("), str_detect(line, "panels-[a-z0-9-]*\\.rds")))
  elsewhere = saves %>% filter(!str_detect(line, "panels_dir"))
  for (i in seq_len(nrow(elsewhere)))
    cat("==> ", elsewhere$script[i], " : saves ", str_extract(elsewhere$line[i], "panels-[a-z0-9-]*\\.rds"),
        " outside panels_dir (WRONG)\n", sep = "")
  unwritten = setdiff(named, unlist(str_extract_all(saves$line, "panels-[a-z0-9-]*\\.rds")))
  cat("  panels:", length(named), "named by the registry,", nrow(elsewhere), "saved outside panels_dir,",
      length(unwritten), "written by no script",
      if (length(unwritten) > 0) paste0("(", paste(unwritten, collapse = ", "), ")\n") else "\n")
}

blocks[["paths"]] = function(){
  # Every folder and table a script names has to be defined in 00-utilities/utilities.R, or defined by the script
  # itself. A script that uses one neither place loads fine until the line runs: bundle-deposit.R used coverage_dir,
  # which 02-figure-cbass-tu-uncoupling.R defined for itself, and died halfway through staging the deposit.
  util_code = readLines(file.path(V, "00-utilities/utilities.R"), warn = FALSE)
  defined_by_utilities = c(na.omit(str_match(util_code, "^([a-z_0-9]+) *(=|<-) ")[, 2]),
                           na.omit(str_match(util_code, "^([a-z_0-9]+) = function")[, 2]))
  scripts = list.files(V, pattern = "\\.R$", recursive = TRUE) %>%
    keep(~ str_detect(.x, "^0[0-9]-")) %>% discard(~ .x == "00-utilities/utilities.R") %>%
    discard(~ str_detect(.x, "/primary-analysis/"))   # the Snakemake pipeline is documentation, not a step
  problems = 0
  for (s in scripts) {
    code = readLines(file.path(V, s), warn = FALSE)
    code = code[!str_starts(str_trim(code), "#")]                       # comments name paths without using them
    bare = str_remove_all(code, '"[^"]*"') %>% str_remove_all("'[^']*'")   # and a file name in a string is not a variable
    used = unique(unlist(str_extract_all(bare, "\\b[a-z_0-9]+_(dir|table|root)\\b")))
    called = unique(unlist(str_extract_all(bare, "\\b[a-z_0-9]+_(dir|table|root)(?= *\\()")))   # a call, not a path
    used = setdiff(used, called)                                                 # e.g. withr::with_dir(), paper_table()
    own = c(na.omit(str_match(code, "([a-z_0-9]+) *(=|<-) ")[, 2]),     # assigned anywhere in the script, including
            na.omit(str_match(code, "function\\(([^)]*)\\)")[, 2]) %>%   # inside a function, and its arguments
              str_split(",") %>% unlist() %>% str_remove("=.*") %>% str_squish())
    unknown = setdiff(used, c(defined_by_utilities, own))
    if (length(unknown) > 0) { cat("==> ", s, " : uses ", paste(unknown, collapse = ", "), " (WRONG)\n", sep = ""); problems = problems + 1 }
  }
  cat("  paths:", length(scripts), "scripts,", problems, "using a folder or table nothing defines\n")
}

blocks[["stats"]] = function(){
  # print-statistics.R recomputes the numbers of the Results from the tables of every other block. They all write into
  # the one results tree of the harness, so there is nothing to stage: it reads tables_dir as it does in a real run.
  # Run alone, the tree may hold nothing and every claim must then say "not computed" - that is a test too, of the
  # path the script takes when a table is missing.
  tables = list.files(paste0(O, "tables"), pattern = "\\.(xlsx|tsv|tsv\\.gz)$")
  cat(" ", length(tables), "tables in the tree (the other blocks write them; run them first for the rest)\n")
  report = character()
  cat("==> 00-utilities/print-statistics.R :",
      tryCatch({ report = capture.output(run(paste0(V, "00-utilities/print-statistics.R"),
                                             util(list(revisions_dir = R)))); "ok" },
               error = function(e) conditionMessage(e)), "\n")
  # Each claim prints its header; a claim the tables cannot answer prints "not computed" under it. The test is that
  # every claim is one or the other: a section that printed neither is a section whose guard let an empty table
  # through, which is the way this script can go wrong without failing.
  claims = which(startsWith(report, "--- "))
  section = function(i) report[seq(claims[i] + 2, if (i < length(claims)) claims[i + 1] - 1 else length(report))]
  computed = map_lgl(seq_along(claims), ~ any(nzchar(str_squish(section(.x))) & !grepl("not computed:", section(.x))))
  named_a_gap = map_lgl(seq_along(claims), ~ any(grepl("not computed:", section(.x))))
  silent = which(!computed & !named_a_gap)
  cat("  statistics:", length(claims), "claims,", sum(computed), "with a computed value,", sum(named_a_gap),
      "naming a missing table;", if (length(claims) > 0 && length(silent) == 0) "none silent (ok)" else "(WRONG)", "\n")
  if (length(silent) > 0) cat("  claims that printed neither a value nor a missing table (WRONG):\n",
                              paste0("    ", report[claims[silent]], collapse = "\n"), "\n")
}

# Run the requested blocks in dependency order
for (b in intersect(all_blocks, args)) { cat("\n#####", b, "\n"); blocks[[b]]() }
cat("\n##### reference\n"); check_reference(update = "--update-reference" %in% commandArgs(TRUE))
