# Shared paths, dictionaries, settings and functions of the revision scripts. Every R script sources this file (after loading its
# libraries), so that the definitions (co-expression matrices, AT adjustment, GC content deciles, the
# tests of the vignettes) are identical everywhere. Decisions and their justification: PARAMETERS.md.

# Paths -----

# Machine-specific folders come from environment variables (set once per machine in ~/.Renviron; defaults: the Mac):
#   REVISIONS_DATA   : large inputs (RNA-seq tables, genomes, iModulonDB data), not in the repository
#   REVISIONS_SERVER : the server project folder (OpDetect TUs, promoter scores, coverage bedgraphs); default: the
#                      server path, else the NAS mounted on a Mac (/PATH/TO/MOUNT/...), found by first_existing()
#   REVISIONS_SOS    : the SOS induction experiment (counts and metadata); default: next to REVISIONS_SERVER on the
#                      NAS, then a local copy under REVISIONS_DERIVED
#   REVISIONS_COVERAGE : the condition bedgraphs (02-transcriptional-units/cbass-locus); same two defaults
# Every folder that is read from the NAS also looks for a local copy under REVISIONS_DERIVED, so that the data deposit
# of the paper (REPRODUCIBILITY.md) can be unpacked and read without mounting anything.
#   REVISIONS_OUTPUT : where tables, panels and figures are written, {output_root}{tables,panels,figures,qc}/ (default: the
#                      results/ folder next to this repository: {project}/scripts/ = the repository, {project}/results/)
#   REVISIONS_DERIVED: large tables derived by the revision scripts, kept out of results/ so that it stays small enough
#                      to share (default: the data/ folder next to this repository, {project}/data/; not REVISIONS_DATA)
revisions_dir = paste0(here::here(), "/")   # this repository: scripts and curated inputs (root marked by .here)
first_existing = function(env, candidates){
  # the environment variable if set, else the first candidate folder that exists (glob patterns allowed), else the first
  if (Sys.getenv(env) != "") return(Sys.getenv(env))
  hits = unlist(lapply(candidates, Sys.glob))
  hits = hits[dir.exists(hits)]
  if (length(hits) > 0) hits[1] else candidates[1]
}
first_existing_file = function(env, candidates){
  # the same for one file: the environment variable if set, else the first candidate that is there, else the first
  if (nzchar(env) && Sys.getenv(env) != "") return(Sys.getenv(env))
  hits = candidates[file.exists(candidates)]
  if (length(hits) > 0) hits[1] else candidates[1]
}
output_root = Sys.getenv("REVISIONS_OUTPUT", paste0(dirname(revisions_dir), "/results/"))
derived_root = Sys.getenv("REVISIONS_DERIVED", paste0(dirname(revisions_dir), "/data/"))
if (!str_ends(derived_root, "/")) derived_root = paste0(derived_root, "/")   # the fallbacks below are built from it

# The candidates of each folder, in order: where it lives on the machines of the paper, then the data deposit unpacked
# under derived_root. Each folder is then assigned on a single line, because the tests patch those lines one by one.
data_candidates = c(paste0(derived_root, "paper-data/"))   # REVISIONS_DATA: the record, unpacked
server_candidates = c(paste0(derived_root, "nas/"))        # in the record, beside the rest
data_root = first_existing("REVISIONS_DATA", data_candidates)
server_dir = first_existing("REVISIONS_SERVER", server_candidates)
# The SOS experiment. In the deposit it sits beside the Picard-T counts, under transcriptomics/, which is where a
# reader looks for sequencing; data_root "sos/" stays a candidate for the layout of the primary analysis
sos_candidates = c(paste0(dirname(server_dir), "/ecoli-defense-sos/"), paste0(data_root, "transcriptomics/sos/"),
                   paste0(data_root, "sos/"), paste0(derived_root, "transcriptomics/sos/"), paste0(derived_root, "sos/"))
sos_dir = first_existing("REVISIONS_SOS", sos_candidates)
for (d in c("data_root", "server_dir", "sos_dir", "output_root", "derived_root")) if (!str_ends(get(d), "/")) assign(d, paste0(get(d), "/"))

# results/ holds one folder per kind of output and none per script, so that a script can be renamed or moved without
# moving its results, and a reader looks for a table in one place. The file name says which analysis wrote it, and the
# comment beside every path in the scripts says which script writes it.
tables_dir = paste0(output_root, "tables/")       # every result table, one file per analysis (read_result_table)
panels_dir = paste0(output_root, "panels/")       # the saved plot objects, read by 00-utilities/figure-panels.R
figures_dir = paste0(output_root, "figures/")     # the panels of the paper, one folder per figure (figure-panels.R)
qc_dir = paste0(output_root, "qc/")               # every plot that is not a panel of the paper: a script's own
                                                  # composite of its panels, and the exploratory and QC figures
website_dir = paste0(output_root, "website/")     # the two tables the interactive site reads (01/05-website-tables.R)

# Supplementary tables 5, 6 and 7 of Wang et al. 2023, the published spatial study Figure 3H reanalyses. A third-party
# supplement, so it is deposited with its provenance rather than fetched (deposit/README.md).
spatial_candidates = paste0(c(data_root, derived_root), "external/41589_2023_1282_MOESM3_ESM.xlsx")
spatial_table = first_existing_file("REVISIONS_SPATIAL_TABLE", spatial_candidates)
# RegulonDB. In the deposit it sits under external/, with the other third-party table redeposited for provenance,
# and not under transcriptomics/, which is this study's own sequencing; the primary analysis keeps it where it was
regulondb_candidates = paste0(c(data_root, data_root, derived_root), c("external/", "transcriptomics/", "external/"),
                              "regulonDB/TuPromOperonTFSet.tsv")
regulondb_table = first_existing_file("REVISIONS_REGULONDB", regulondb_candidates)   # 03-gene-sets, 05/sigma-factors
# The transcription units of RegulonDB, which 02-transcriptional-units/02 benchmarks the OpDetect calls against. A
# different release file from the one above, kept beside it in the deposit (02/02 reads it through the same folder)
regulondb_tus_candidates = paste0(c(paste0(server_dir, "transcriptional-units/"), data_root, data_root, derived_root),
                                  c("", "external/", "transcriptomics/", "external/"), "regulonDB/TUSet.tsv")
regulondb_tus_table = first_existing_file("", regulondb_tus_candidates)   # 02/02 (benchmark). No variable of its own:
# 02/02 is Python and resolves the same candidates itself, so REVISIONS_SERVER and REVISIONS_DATA are the two knobs
# and the check in run-all.R cannot disagree with the script

# The per-condition coverage the CBASS figure reads (curated runs merged, -bga, as OpDetect): on the NAS, or in the
# deposit, which carries the CBASS locus alone (deposit/README.md)
coverage_candidates = paste0(c(server_dir, data_root, derived_root), "coverage/condition-bedgraphs")
coverage_dir = first_existing("REVISIONS_COVERAGE", coverage_candidates)
for (d in c(tables_dir, panels_dir, qc_dir))      # every script that sources this file may write to the three of them
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

preprocessing_dir = paste0(derived_root, "processed/")                         # 01: the large tables (expression, GC, SOS experiment)

# The five tables 01-data-preprocessing/from-counts rebuilds from the featureCounts summary and the iModulonDB compendia.
# A run regenerates them into preprocessing_dir and every later step reads that copy, because each step of run-all.R is
# its own session; without it the published copy is read, so a machine that has the paper's own data still works. This
# is what lets a clone reproduce the figures from the counts alone (deposit/README.md).
paper_table = function(name, published) if (file.exists(paste0(preprocessing_dir, name))) paste0(preprocessing_dir, name) else published
tu_results_dir = paste0(server_dir, "transcriptional-units/results/")      # server steps (many CPUs): OpDetect TUs (02/01) and
                                                                           # RBS / promoter scores (02/03), read in place (mount)
tu_local_candidates = paste0(c(data_root, derived_root), "transcriptional-units/")   # or a copy of them, in the deposit or
for (d in tu_local_candidates)                                                     # next to it (E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz,
  if (!file.exists(paste0(tu_results_dir, "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")) &&   # {strain}-RBS-PROMOTER-SCORES.tsv.gz),
      file.exists(paste0(d, "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz"))) tu_results_dir = d   # when the NAS is not mounted
# The iModulonDB compendia: the copy of the paper, or the one 01-data-preprocessing/fetch-imodulondb.R downloads
# (pinned versions). They are public, so they are fetched rather than deposited (deposit/README.md).
imodulondb_candidates = c(paste0(derived_root, "imodulondb/"), paste0(data_root, "transcriptomics/imodulons/"))   # cache first: it
data_dir = first_existing("REVISIONS_IMODULONDB", imodulondb_candidates)   # is written to, and the deposit may be read-only
genome_dir = paste0(data_root, "genomes/ecoli-references/")                # Picard-T genomes: {strain}/{strain}-bakta/, {strain}-genomad/
imodulons_genome_dir = paste0(data_root, "genomes/imodulons-references/")  # iModulons genomes: {species}/{assembly}/
picardt_counts_table = paste0(data_root, "transcriptomics/ecoli/SUMMARY-15-STRAINS-feature-counts-summary.tsv.gz")   # featureCounts of the
                                                                                                                     # mapping pipeline (01-data-preprocessing/from-counts)
picardt_runs_table = paper_table("E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz", paste0(data_root, "transcriptomics/ecoli/E.COLI-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz"))   # from-counts/01
deseq2_table = paper_table("E.COLI-SUMMARY-DESEQ2.tsv.gz", paste0(data_root, "transcriptomics/ecoli/E.COLI-SUMMARY-DESEQ2.tsv.gz"))   # from-counts/02: DESeq2 per strain, design ~ condition
deseq2_reference_medium = "LB_37_C"   # DESeq2 contrasts of the paper: each medium vs LB 37°C within a phase, ON vs Expo within a medium
deseq2_medium_labels = c("LB_37_C" = "LB 37°C", "LB_20_C" = "LB 20°C", "LB_NaCl" = "LB + 10g/L NaCl",
                         "LB_pH_5_25" = "LB pH 5,25", "LB_pH_8_75" = "LB pH 8,75", "M9_glucose" = "M9 +2% glucose")   # DESeq2 condition names
deseq2_comparison_levels = c("Exponential", "Overnight", "Overnight vs exponential")
de_padj_threshold = 0.05      # DE calls (Figure 3g, SOS experiment): padj <= de_padj_threshold and |log2 FC| >= de_log2fc_threshold,
de_log2fc_threshold = 1       # as the paper (00-utilities/expression.R de_status)

                                                               # (feature-counts-summary.tsv.gz), mapping rates, metadata.tsv
sos_contrasts = tribble(~contrast, ~condition_1, ~condition_2, ~label,   # DESeq2 contrasts of the SOS experiment (log2 condition_1 /
  "H2O2", "w", "wo", "H2O2 vs untreated",                                # condition_2), run in every strain whose runs (metadata.tsv
  "recA", "precA", "pV", "precA vs empty vector")                         # Condition) include both conditions

condition_clr_table = paste0(preprocessing_dir, "E.COLI-PICARDT-CONDITION-CLR.tsv.gz")                    # 01-picardt-correlations.R
run_clr_table = paste0(preprocessing_dir, "E.COLI-PICARDT-RUN-CLR.tsv.gz")                                # 01-picardt-correlations.R
gene_gc_table = paste0(preprocessing_dir, "GENE-GC.tsv.gz")                                              # 03-compute-GC.py
imodulons_transcripto_table = paste0(preprocessing_dir, "IMODULONS-SUMMARY-TRANSCRIPTO-PROCESSED.tsv.gz")   # 02-data-process-imodulons-uncentred.R
sos_clr_table = paste0(preprocessing_dir, "E.COLI-SOS-CLR.tsv.gz")         # 04-sos-experiment.R: CLR per strain, run and CDS
sos_deseq2_table = paste0(preprocessing_dir, "E.COLI-SOS-DESEQ2.tsv.gz")   # 04-sos-experiment.R: DESeq2 per strain and contrast
sos_qc_table = paste0(tables_dir, "qc-sos-sequencing.tsv")      # 04-sos-experiment.R: reads per run and feature type
# An iModulons table: the copy from-counts/03 rebuilt if there is one, else the compendia folder of this machine, else the
# deposit's imodulons/ folder. That folder is deliberately not the compendia folder, so unpacking the deposit never
# shadows the cache fetch-imodulondb.R writes into (deposit/README.md).
imodulons_table = function(name, rebuilt = TRUE)
  first_existing_file("", c(if (rebuilt) paste0(preprocessing_dir, name), paste0(data_dir, name),
                            paste0(data_root, "imodulons/", name)))

defenses_table = imodulons_table("IMODULONS-DEFENSES-SUMMARY.tsv.gz", rebuilt = FALSE)   # a DefenseFinder run: deposited
gff_table = imodulons_table("IMODULONS-SUMMARY-GFFs.tsv.gz")   #from-counts/03
membership_table = imodulons_table("IMODULONS-SUMMARY-MEMBERSHIP.tsv.gz")   #from-counts/03
trn_table = imodulons_table("IMODULONS-SUMMARY-TRNs.tsv.gz")   #from-counts/03: the TRN of every
                                                                            # compendium compiled (reference, regulator,
                                                                            # im_gene_id); read in place of the {dataset}/trn.csv
                                                                            # files, whose columns are not named alike
# The gene ids and the sample ids of every compendium (from-counts/03): what 02-data-process-imodulons-uncentred.R needs from
# the published X matrices, at a few hundred kB instead of several hundred MB
imodulons_index_table = imodulons_table("IMODULONS-COMPENDIUM-INDEX.tsv.gz")
# The published X matrices themselves (reference-centred log2(TPM + 1)), which only two things need: the S. enterica
# strain-to-core id mapping, and the offset check of the uncentred matrices (--check). The deposit therefore carries the
# S. enterica matrix alone, and the table is read as whatever subset of the compendia it holds (deposit/README.md).
imodulons_x_table = imodulons_table("IMODULONS-SUMMARY-LOGTPM.tsv.gz", rebuilt = FALSE)

# Google Sheets: every Sheet the scripts read, defined here only (00-utilities/snapshot-sheets.R saves them all). They
# are the five supplementary tables of the paper and nothing else, so that the deposit at the end can stand in for them
# (sheets_snapshot_dir). The curated columns of each are kept by hand; the rest is deposited output and is not read.
#
# 1. Defense and genomic predictions: the one curated source of the defense annotation of both collections: the contig
#    and provirus overviews, the defense genes with their system localization, the defense islands and the effector
#    annotations. Tabs: "Picard-T defenses", "iModulons defenses", "Picard-T contig overview", "iModulons contig
#    overview", "Picard-T provirus overview", "iModulons provirus overview", "Picard-T defense islands", "iModulons
#    defense islands", "Defense effectors", "README". Checked against its inputs by 00-utilities/check-suppl-table-1.R
# 2. Picard-T curation: the run curation (tab "Pangenome-based curation": run QC) and the gene lists of the marker
#    panels (tabs "QS Genes", "Lac Operons"); its two QC tabs are output
# 3. SOS induction: strains and qRT-PCR of the recA induction. No script reads it, and it is here so that
#    snapshot-sheets.R captures all five tables for the deposit
# 4. Local regulation: the reporter constructs (tab "Constructs", whose first six columns are read; the rest are the
#    output of 0-prep-TF-data.R, carried over by hand), with the strain, plasmid and promoter tables
# 5. CRISPR interference assay: one row per transformation (tab "Results", with the replicates excluded on control
#    failures flagged and commented), Figure 5c
suppl_table_1_ss = "15WngxCg64QXe_V2bg0B7QhuB6crJIZHIcR-vM_b0ZfE"
suppl_table_2_ss = "1rtQMeV_aTYiASPhjbyqNi9xEgPqMDi-2QUY7R_rvKAM"
suppl_table_3_ss = "1zaOvqpgJzbeBFQx9tntG5DvZBp9DPaBEJYWljFtSO7Q"
suppl_table_4_ss = "1FsXeHUKUQ9dF0DuxllP58IPpK0U-z8kO4pOSDaHmQNY"
suppl_table_5_ss = "10C5ep-5MXPz2H9BcOnWB5s8OKYtEbEgnscNH9DBw550"
sheets = c(suppl_table_1 = suppl_table_1_ss, suppl_table_2 = suppl_table_2_ss, suppl_table_3 = suppl_table_3_ss,
           suppl_table_4 = suppl_table_4_ss, suppl_table_5 = suppl_table_5_ss)   # registry: snapshot-sheets.R, read_curated()
tf_reporter_file = paste0(tables_dir, "main-04efgh-tf-reporter.xlsx")   # written by 07-local-regulation/0-prep-TF-data.R

# Sheets are read without a Google sign-in (they must be shared as "anyone with the link can view"), so that the
# pipeline runs on any machine, from Rscript or a server; REVISIONS_SHEETS_AUTH=user reads them with the Google account
# signed in with googlesheets4 (for Sheets that are not link-shared)
sheets_auth = Sys.getenv("REVISIONS_SHEETS_AUTH", "none")
if (sheets_auth == "none") googlesheets4::gs4_deauth()
sheets_snapshot_dir = paste0(data_root, "supplementary-tables/")   # the record's copy of the five tables
                             # (e.g. paste0(output_root, "supplementary-tables-2026-11-12/")) to rerun
                             # from the Sheets as they were then

read_curated = function(ss, sheet, col_types = NULL, ...){
  # googlesheets4::read_sheet, or the same tab from the snapshot when sheets_snapshot_dir is set (one .xlsx per Sheet,
  # named as in `sheets`); col_types = "c" reads every column as text, as googlesheets4
  if (is.null(sheets_snapshot_dir) || identical(sheets_snapshot_dir, "")) {
    return(tryCatch(googlesheets4::read_sheet(ss = ss, sheet = sheet, col_types = col_types, ...), error = function(e)
      stop("Well, could not read tab '", sheet, "' of Sheet ", ss, ": ", conditionMessage(e),
           if (sheets_auth == "none") "\nIs the Sheet shared as 'anyone with the link can view'? (or set REVISIONS_SHEETS_AUTH=user)", call. = FALSE)))
  }
  name = names(sheets)[match(ss, sheets)]
  assertthat::assert_that(!is.na(name), msg = paste("Well, this Sheet is not in the registry (00-utilities `sheets`):", ss))
  file = file.path(sheets_snapshot_dir, paste0(name, ".xlsx"))
  readxl::read_excel(file, sheet = sheet, col_types = if (identical(col_types, "c")) "text" else NULL, guess_max = 1e5)
}

snapshot_sheets = function(dir){
  # Every Sheet of `sheets` as it is today, in dir: one .xlsx per Sheet named as in `sheets`, every tab, plus
  # manifest.tsv. Written by 00-utilities/snapshot-sheets.R and, into the deposit, by 00-utilities/bundle-deposit.R
  assertthat::assert_that(is.null(sheets_snapshot_dir),
                          msg = "Well, sheets_snapshot_dir is set: unset it to snapshot the live Sheets")
  if (sheets_auth == "none") googledrive::drive_deauth()   # as googlesheets4, above
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  taken = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  flatten = function(x)   # googlesheets4 reads a column of mixed types as a list: written as text, one value per cell
    mutate(x, across(where(is.list), ~ map_chr(.x, ~ if (length(.x) == 0 || all(is.na(.x))) NA_character_ else
      paste(as.character(.x), collapse = ";"))))
  manifest = imap_dfr(sheets, function(id, name){
    tabs = googlesheets4::sheet_names(id)
    tables = map(set_names(tabs), ~ flatten(googlesheets4::read_sheet(ss = id, sheet = .x)))
    names(tables) = str_sub(names(tables), 1, 31)   # Excel limit on sheet names
    writexl::write_xlsx(tables, file.path(dir, paste0(name, ".xlsx")))
    modified = googledrive::drive_get(googledrive::as_id(id))$drive_resource[[1]]$modifiedTime
    tibble(sheet = name, id = id, tab = tabs, rows = map_int(tables, nrow), columns = map_int(tables, ncol),
           modified_on_drive = modified, snapshot = taken)
  })
  write_tsv(manifest, file.path(dir, "manifest.tsv"))
  manifest
}

# Dictionaries and constants -----

sp_names = c(
  "streptomyces" = "Streptomyces albidoflavus",
  "paeruginosa" = "Pseudomonas aeruginosa",
  "salmonella" = "Salmonella enterica",
  "acinetobacter" = "Acinetobacter baumannii",
  "psyringae" = "Pseudomonas syringae",
  "bacillus" = "Bacillus subtilis",
  "pputida" = "Pseudomonas putida",
  "mycobacterium" = "Mycobacterium tuberculosis",
  "ecoli" = "Escherichia coli",
  "synechococcus" = "Synechococcus elongatus",
  "sulfolobus" = "Sulfolobus acidocaldarius"
)

# Picard-T strain codes of the run names (B{strain}-M{medium}-R{replicate}-{phase}); from the lab helper resources.R
picardt_strain_codes = c(
  "B1" = "IAI46", "B2" = "ECOR-44", "B3" = "ECOR-46", "B4" = "NILS19", "B5" = "NILS44", "B6" = "381A", "B7" = "536",
  "B8" = "BDX03", "B9" = "LM33", "B10" = "BE", "B11" = "BL21", "B12" = "BW25113", "B13" = "ECOR-49", "B14" = "NILS04",
  "B15" = "NILS08"
)

# The strains of the Picard-T collection in the order of the phylogeny of Figure 1E, which is rendered from a tree
# outside this repository and names the rows of Figure 1F and 1G
# Gene arrows as polygons (body + head), head = 62% of the gene, capped at head_bp: the gene tracks of the figures
gene_arrow = function(start, end, strand, head_bp, body = 0.3, head = 0.4) {
  len = end - start
  h = pmin(0.62 * len, head_bp)
  if (strand == "+") {
    tibble(x = c(start, end - h, end - h, end, end - h, end - h, start),
           y = c(-body, -body, -head, 0, head, body, body))
  } else {
    tibble(x = c(end, start + h, start + h, start, start + h, start + h, end),
           y = c(-body, -body, -head, 0, head, body, body))
  }
}

# A locus laid out for drawing, from a table with start, end and strand. start, end and strand stay the genome's and
# are what the result tables carry; drawn_start, drawn_end and drawn_strand are the same genes mirrored when most of
# them are on the minus strand, and x is the midpoint the points above the track sit on. The rows come back in the
# order they are drawn in.
#
# mirror_if_minus turns a locus carried on the minus strand, which on its genomic coordinates reads right to left,
# so that it reads in the direction it is transcribed. It is off by default, and Figure 5 is the one caller that asks
# for it: a CRISPR-Cas locus has a canonical representation a reader expects, cas3 then the cascade genes then cas1
# and cas2, and the two strains of that figure carry theirs in opposite orientations, so one of the two has to be
# turned for them to be read against each other. An R-M system (Figure 3A) and an island (Figure 4C) have no such
# convention, and for them the genome's own coordinates are the honest frame.
# The mirror turns the track and whatever else is drawn on the same coordinate at once. The strand of each gene is
# kept either way, so a gene that runs against its locus still points against it.
orient_locus = function(locus, mirror_if_minus = FALSE){
  assertthat::assert_that(all(c("start", "end", "strand") %in% names(locus)),
                          msg = "Well, a locus to orient needs start, end and strand")
  assertthat::assert_that(nrow(locus) > 0, msg = "Well, there is no gene to orient")
  flip = mirror_if_minus && mean(locus$strand == "-") > 0.5   # not `mirrored`: inside mutate() that column masks it
  mirror = min(locus$start) + max(locus$end)
  message(sprintf("locus of %d genes, %d of them on the minus strand: drawn %s", nrow(locus),
                  sum(locus$strand == "-"),
                  if (flip) "mirrored, in the direction it is transcribed" else "on its genomic coordinates"))
  locus %>%
    mutate(mirrored = flip, mirror_bp = mirror,
           drawn_start = if (flip) mirror - end else start,
           drawn_end = if (flip) mirror - start else end,
           drawn_strand = if (flip) chartr("+-", "-+", strand) else strand,
           x = (drawn_start + drawn_end) / 2) %>%
    arrange(drawn_start)
}

# The kb labels of an axis under a track that orient_locus() may have mirrored: a mirrored locus runs backwards and
# its axis still carries the genome's coordinates. A closure over the one number it needs, and not over this
# function, because a panel is saved to an rds and drawn later in a session where 00-utilities is not sourced: a
# labeller that looks a function up by name there fails, which is what the fresh-session check of Figure 4 caught.
locus_bp_labels = function(locus){
  mirror = first(locus$mirror_bp)
  mirrored = first(locus$mirrored)
  function(x) paste0(format(round((if (mirrored) mirror - x else x) / 1000), big.mark = "'"), " kb")
}

# The medium of a run or a condition, from the code in its name (B{strain}-M{medium}-{phase})
run_medium = function(condition) unname(medium_dict[str_extract(condition, "M[0-9]+")])

# The treemaps of Figure 1 (D and H) are filled by family, not by type: R-M, CRISPR-Cas and everything else, in the
# three colours the rest of the figure uses for the chromosome, the plasmids and the phages
# (the figure sets "R-M" with an en dash; the label is typeset when the figure is composed)
is_crispr_cas = function(defense_type)
  # The curated sheet names this type Cas, as DefenseFinder does; CRISPR-Cas is the label the figures print, and Cas3
  # is a gene of it (defense_annotation), not a type. Both spellings are accepted so that relabelling the sheet empties
  # no panel: matching ^CRISPR alone matched nothing, and figure-5ab stopped on "the curated defense genes hold no
  # CRISPR-Cas system" after a run of 54 steps.
  !is.na(defense_type) & (defense_type == "Cas" | str_detect(defense_type, regex("^CRISPR", ignore_case = TRUE)))

treemap_colors = c("R-M" = "#FBB7A0", "CRISPR-Cas" = "#899563", "Other defense type" = "#3F637F")

# The two strains Figure 5 follows, each in the medium its interference assay is run in, and the colour each is drawn
# in. Here rather than in one of the scripts, because Figure 5B draws them keyed by medium code and Figure 5C keyed by
# temperature, and a colour that drifts between the two panels of one figure is the kind of thing nobody notices
example_strain_colors = c("ECOR-46" = "#FBB7A0", "BW25113" = "#467681")

# Where a contig or a defense system sits, as the preprint draws it: the values of the "genomad" column of the two
# contig overviews and of the "system_localization" column of the two defenses tabs of Supplementary Table 1. Both
# Figure 1 scripts (Picard-T and iModulons) read these; they defined them identically before
localization_levels = c("chromosome", "prophage", "plasmid", "phage", "unknown")
color_palette_chr = c(   # the colours of Figure 1B-C and 1F-G
  "chromosome" = "#3F637F",
  "plasmid" = "#899563",
  "phage" = "#FBB7A0",
  "prophage" = "#A3B4C1",
  "unknown" = "grey75"
)

# The M9 +2% glucose overnight run whose CBASS profile drives the negative correlations of the NILS08 locus. Suppl.
# Figure 3B draws that condition twice, with it and without it, and Figure 2H is drawn without it: the panel the
# supplement supports rather than the one it argues against. Here, so that the two cannot name different runs.
cbass_excluded_run = "B15-M7-R3-ON"
treemap_family = function(defense_type)
  factor(case_when(str_detect(defense_type, regex("^R[-\u2013]?M$", ignore_case = TRUE)) ~ "R-M",
                   is_crispr_cas(defense_type) ~ "CRISPR-Cas",
                   .default = "Other defense type"),
         levels = names(treemap_colors))

picardt_phylo_order = c("BE", "BW25113", "NILS08", "BL21", "NILS04", "ECOR-44", "BDX03", "ECOR-46", "ECOR-49",
                        "NILS19", "LM33", "NILS44", "IAI46", "381A", "536")
assertthat::assert_that(setequal(picardt_phylo_order, picardt_strain_codes),
                        msg = "Well, picardt_phylo_order and picardt_strain_codes do not hold the same strains")

picardt_condition = function(run_accession, reference){
  # Condition of a Picard-T run: its name without the replicate, B{strain}-M{medium}-{phase}, with the code of the strain
  # the run belongs to (reference, the curation's cluster strain). A run reassigned by the curation (a swap: its reads
  # are those of another strain than its label) keeps the code of its label in its name; it becomes a replicate of its
  # medium and phase in the strain it was reassigned to (as the paper), not a condition of its own.
  code = names(picardt_strain_codes)[match(reference, picardt_strain_codes)]
  assertthat::assert_that(!anyNA(code), msg = "Well, a strain has no code in picardt_strain_codes")
  str_replace(str_remove(run_accession, "-R[^-]+"), "^B[^-]+", code)
}

# Picard-T medium codes of the run names (B{strain}-M{medium}-R{replicate}-{phase}); from the lab helper variables.R
medium_dict = c(
  "M1" = "LB 37°C",
  "M2" = "LB 20°C",
  "M4" = "LB + 10g/L NaCl",
  "M5" = "LB pH 5,25",
  "M6" = "LB pH 8,75",
  "M7" = "M9 +2% glucose"
)

# iModulonDB dataset folder of each compendium (data_dir/{dataset}/iM_table.csv, sample_table.csv); from variables.R
# The compendium whose iModulon tables each species is described by: the memberships, the TRN and the gene ids of
# membership_table, trn_table and gff_table, as the paper's variables.R lists them (its data-process-imodulons.R loops
# over this dictionary). Do not trim it to the eleven species of sp_names: three of these compendia publish only centred
# matrices, so they have no expression table and every analysis drops them on the join, but their rows are in the
# published tables and from-counts/03 has to rebuild the same ones.
#
# The uncentred expression chain uses a different list, and deliberately so: for E. coli it reads e.coli-precise-1k,
# because e.coli-modulome publishes no uncentred matrix. That list is
# 01-data-preprocessing/IMODULONS-UNCENTRED-SOURCES.xlsx, which is its authority, and the two are tied together by the
# compendium index from-counts/03 writes, which covers both.
imodulons_dataset_dict = c(
  "streptomyces" = "s.albidoflavus-modulome",
  "paeruginosa" = "p.aeruginosa-precise-411",
  "salmonella" = "s.enterica-modulome-core",
  "acinetobacter" = "a.baumannii-precise-139",
  "psyringae" = "p.syringae-precise-202",
  "bacillus" = "b.subtilis-modulome",
  "vibrio" = "v.natriegenes-precise-148",
  "pputida" = "p.putida-precise-321",
  "mycobacterium" = "m.tuberculosis-modulome",
  "ecoli" = "e.coli-modulome",
  "staph" = "s.aureus-precise-165",
  "synechococcus" = "s.elongatus-precise-300",
  "sulfolobus" = "s.acidocaldarius-modulome",
  "streptococcus" = "s.pyogenes-modulome"
)

# Reference genome assembly of each compendium (imodulons_genome_dir/{species}/{assembly}/); from variables.R
imodulons_genomes_dict = c(
  "streptomyces" = "GCF_000359525.1",
  "paeruginosa" = "GCA_000006765.1",
  "salmonella" = "GCF_000006945.2",
  "acinetobacter" = "GCA_000963815.1",
  "psyringae" = "GCF_000007805.1",
  "bacillus" = "GCF_000009045.1",
  "vibrio" = "GCF_001456255.1",
  "pputida" = "GCA_000007565.2",
  "mycobacterium" = "GCF_000195955.2",
  "ecoli" = "GCF_000005845.2",
  "staph" = "GCF_000017085.1",
  "synechococcus" = "GCA_000012525.1",
  "sulfolobus" = "GCF_000012285.1",
  "streptococcus" = "GCA_001021955.1"
)

n_gc_bins = 10            # GC content deciles of the non-defense genes of a genome (1 = AT-rich)
at_profile_decile = 1     # AT-rich profile (AT adjustment): median CLR of the genes of GC decile 1
n_control_display = 300   # background genes kept per genome, adjustment and marker for the violins, shown option only (tests use all genes)

# Storyline: the raw signal, then what AT richness (the H-NS layer of Figure 3) explains. No growth phase adjustment: it
# applies to Picard-T only (the compendia have no common phases) and has no biological motivation of its own here
adjustment_levels = c("raw", "AT adjusted")

# Correlation options: every co-expression analysis computes its correlations with each method and each kind of
# Picard-T sample (and its adjustments), in its result tables; each figure shows one, set by its own parameters
# (method, adjustment) and, for the samples, by display_samples here, so that one switch redraws every figure across
# runs as in the preprint. Across runs, replicate runs count as independent samples: p-values are anti-conservative
# (shown for comparison with the preprint, not tested on).
correlation_methods = c("pearson", "spearman")
sample_kinds = c("conditions", "runs")   # conditions: replicate runs averaged (the revision); runs: every run (the preprint)
display_samples = "conditions"           # the Picard-T samples of every figure: "conditions" or "runs"
# iModulons: samples (every sample) or conditions (replicate samples averaged by project and condition of the
# iModulonDB sample table), and three centrings of the compendium: uncentred CLR (02-data-process-imodulons-uncentred.R;
# levels comparable across projects, but correlations across a compendium then also follow the offsets between
# projects: lab, strain, medium), project centred (each gene minus its mean in its project: responses within projects
# only) and reference centred (the iModulonDB X matrices of the preprint: log2(TPM + 1) minus the project's reference
# condition, IMODULONS-SUMMARY-LOGTPM.tsv.gz). Expression levels and ranks always use the uncentred values.
imodulons_sample_kinds = c("conditions", "samples")
centring_kinds = c("project centred", "uncentred", "reference centred")
display_imodulons_samples = "conditions"   # the iModulons samples of every figure
display_centring = "project centred"       # the iModulons centring of every figure ("reference centred": the preprint)
vignette_method = "pearson"              # the method of the gene-set and marker figures (Figure 3K, vignettes 05-10):
                                         # Pearson, as their adjustments (phase, AT) are linear (partial correlations)

# The correlation option each figure shows (every script computes every option; set here once, read by all the scripts
# of a figure, so that its panels cannot disagree). Rationale in PARAMETERS.md and README (Correlation options).
figure2_method = "pearson"           # Figure 2f-h and its supplements: genome-wide pair distributions, as the preprint
figure2_adjustment = "raw"           # Figure 2 shows co-expression as observed; adjustments start with Figure 3
locus_method = "spearman"            # one locus over ~13 conditions (the CRISPR-AT follow-up): one extreme condition can drive a Pearson r
figure4_method = "spearman"          # Figure 4 (a-d, g), its supplements (homologous systems, island adjustments) and the
                                     # iModulons islands and regulators: system level, ~13 conditions per strain
figure4_adjustment = "AT adjusted"   # Figure 4: what islands and local regulators add beyond the AT-rich (H-NS) layer of
                                     # Figure 3 (the growth phase adjustment has no such motivation)
imodulons_adjustment = "raw"         # the iModulons system pairs, islands and regulators (Suppl. Fig. 12, Figure 4I):
                                     # H-NS is shown in E. coli only, so those panels are drawn unadjusted. It lives
                                     # here rather than in figure-imodulons-global-local.R so that print-statistics.R
                                     # reports the option its panels draw, not Figure 4's

# Options computed: every option (REVISIONS_OPTIONS unset or "all", for the final runs), or only the options the
# figures show (REVISIONS_OPTIONS=shown, e.g. Rscript run-all.R --shown: Picard-T display_samples, iModulons
# display_imodulons_samples and display_centring, the vignettes and gene sets with vignette_method only), for fast
# iterations: the option tables (*-correlation-options.tsv) then hold only these
# A plot printed at the top level of a script opens the default device. Under Rscript that device is a pdf in the
# working directory, so a run left Rplots.pdf at the root of the repository. The scripts print their plots on purpose,
# since ggsave() without a plot argument saves last_plot(), so the print stays and the device is sent nowhere
if (!interactive()) options(device = function(...) grDevices::pdf(NULL))

options_mode = Sys.getenv("REVISIONS_OPTIONS", "all")
assertthat::assert_that(options_mode %in% c("all", "shown"), msg = "Well, REVISIONS_OPTIONS is \"all\" or \"shown\"")
vignette_methods = correlation_methods   # methods of the gene-set and marker vignettes (05-10)
if (options_mode == "shown"){
  sample_kinds = display_samples
  imodulons_sample_kinds = display_imodulons_samples
  centring_kinds = display_centring
  vignette_methods = vignette_method
}

shown_option = function(x, method = vignette_method){
  # the rows of a result table that a figure shows: Picard-T samples of display_samples, iModulons samples and centring
  # of display_imodulons_samples and display_centring (rows with a centring other than "none"), and the method (tables
  # without these columns are returned as they are)
  m = method
  if ("samples" %in% names(x)){
    imodulons = if ("centring" %in% names(x)) !is.na(x$centring) & x$centring != "none" else rep(FALSE, nrow(x))
    x = x[ifelse(imodulons, x$samples == display_imodulons_samples & x$centring == display_centring, x$samples == display_samples), ]
  }
  if ("method" %in% names(x)) x = x %>% filter(method == m)
  x
}

# Small helpers -----

as_number = function(x) as.numeric(str_replace(as.character(unlist(x)), ",", "."))   # decimals read as text with some locales

rank_columns = function(mat) apply(mat, 2, rank)   # Spearman r = Pearson r of the ranks (average ranks for ties, as cor)

percentile_of = function(x, background){
  # The empirical percentile of each value of x among a background: the share of the background strictly below it, in
  # percent. A defense system's correlation or log2 fold change among the genes it is compared with, mostly.
  # Strictly below, and NA for the whole vector if the background has a missing value, as at each call site before this
  # function existed (mean(background < x)); findInterval gives the same value without a pass over the background per
  # element of x. Note that ecdf() counts ties as below and drops missing values, so it is a different quantity: the
  # two gc_decile / r2_percentile uses of it are deliberate and are not this function.
  if (anyNA(background)) return(rep(NA_real_, length(x)))
  # the share first and the 100 last, as mean(background < x) * 100 did: (100 * k) / n differs from (k / n) * 100 by an
  # ulp, which is invisible in a figure but turns every table into a diff
  findInterval(x, sort(background), left.open = TRUE) / length(background) * 100
}

row_medians = function(m){
  # Median of each row: NA for a row that has one, and NA for every row of a matrix with no column, as a gene set with
  # no gene in the matrix gives. matrixStats does it in C (installed with DESeq2, and declared in run-all.R)
  if (ncol(m) == 0) return(setNames(rep(NA_real_, nrow(m)), rownames(m)))
  setNames(matrixStats::rowMedians(m, useNames = FALSE), rownames(m))
}
profiles = function(mat, groups) sapply(groups, function(g) row_medians(mat[, g, drop = FALSE]), simplify = "matrix")   # median CLR of each group of genes

# Result tables -----

write_result_tables = function(tables, file, max_rows = 1e6){
  # One sheet per table (writexl); a table too long for a sheet (xlsx: 1,048,576 rows; e.g. the background genes of the
  # MGE vignette for every correlation option) is written next to the file as {file}-{table}.tsv.gz, and its sheet
  # says where (read back by read_result_table)
  for (n in names(tables)[map_lgl(tables, ~ nrow(.x) >= max_rows)]){
    path = str_replace(file, "\\.xlsx$", paste0("-", n, ".tsv.gz"))
    write_tsv(tables[[n]], path)
    message(sprintf("  %s: %d rows, written to %s", n, nrow(tables[[n]]), path))
    tables[[n]] = tibble(moved_to = basename(path), rows = nrow(tables[[n]]))
  }
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  writexl::write_xlsx(tables, file)
}

read_result_table = function(file, sheet){
  # a sheet of a file written by write_result_tables, or the tsv.gz it points to
  x = readxl::read_excel(file, sheet = sheet)
  if (identical(names(x), c("moved_to", "rows"))) return(read_tsv(file.path(dirname(file), x$moved_to[1]), show_col_types = FALSE))
  x
}

# Functions, by topic (definitions in the files below; paths and settings above) -----

utilities_dir = paste0(revisions_dir, "00-utilities/")   # this folder
for (f in c("expression.R", "vignettes.R", "figure-helpers.R", "regulators.R")) source(paste0(utilities_dir, f))
