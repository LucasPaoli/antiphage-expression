#!/usr/bin/env python
# -*- coding: utf-8

"""
The goal of this script is to prepare the tables behind the CBASS TU figure (NILS08) as one
multi-sheet Excel file in results/, read directly (readxl) by 02-figure-cbass-tu-uncoupling.R, as the
other prep outputs (no upload). Per-base coverage is not included: R reads it from the bedgraphs.

Sheets:
  - locus        : contig and window plotted (TU +/- flanks)
  - tracks       : conditions shown (merged condition bedgraphs), with labels
  - genes        : CBASS TU genes (from the OpDetect TU map, 02-transcriptional-units/01-run-opdetect.py) with Bakta coordinates
  - sd_sites     : Shine-Dalgarno sites (located as the best duplex of -20..-1 with the 16S anti-SD)
                   with OSTIR translation initiation rate and genome percentile (02-transcriptional-units/03-score-rbs-promoters.py),
                   and the transition each site is closest to (marked in the figure)
  - transitions  : the two coverage transitions between the three modules
  - core_windows : the reference used to normalise each track's coverage (plateau_gene: the cyclase)
"""

# Imports ----------------------------------------------------------------------

from pathlib import Path

from Bio.Seq import Seq

import polars as pl
import RNA  # ViennaRNA python bindings
import glob
import os

# Machine-specific folders, from environment variables as in 00-utilities/utilities.R (defaults: server and Mac)
def first_existing(env, *candidates):
    """The environment variable if set, else the first candidate folder that exists (glob patterns allowed), else the first."""
    if os.environ.get(env):
        return Path(os.environ[env])
    for pattern in candidates:
        for hit in sorted(glob.glob(pattern)):
            if Path(hit).is_dir():
                return Path(hit)
    return Path(candidates[0])


SERVER_DIR = first_existing("REVISIONS_SERVER", "/PATH/TO/SERVER/PROJECT",   # server
                            "/PATH/TO/MOUNT/PROJECT",                            # NAS mounted on a Mac
                            "/PATH/TO/MOUNT/PROJECT")
DATA_ROOT = Path(os.environ.get("REVISIONS_DATA", "/PATH/TO/DATA"))
GENOMES_DIR = first_existing("REVISIONS_GENOMES", "/PATH/TO/GENOMES",   # server
                             str(DATA_ROOT.joinpath("genomes/ecoli-references")))   # local copy (as genome_dir in 00-utilities)
def repository_root():
    # The repository, found by the .here marker as R's here::here() does. Counting parents instead would make the path
    # depend on how deep in the tree the script sits, and so break silently when a script moves folder.
    here = Path(__file__).resolve()
    for folder in here.parents:
        if folder.joinpath(".here").exists():
            return folder
    raise RuntimeError("no .here folder above " + str(here) + ": is the script inside the repository?")


OUTPUT_ROOT = Path(os.environ.get("REVISIONS_OUTPUT", repository_root().parent.joinpath("results")))   # default: results/ next to the repository

# Config -----------------------------------------------------------------------

strain = "NILS08"
genome_dir = GENOMES_DIR      # {strain}/{strain}-bakta/{strain}.gff3
# The server folder, or its copy in the data deposit, as the R scripts resolve it (00-utilities/utilities.R:
# tu_local_candidates). A clone with the deposit and no NAS reads the deposited copy; REVISIONS_SERVER and
# REVISIONS_DATA are the two knobs, as on the R side.
tu_dir = first_existing("", str(SERVER_DIR.joinpath("transcriptional-units/results")),
                        str(DATA_ROOT.joinpath("transcriptional-units")))      # 02-transcriptional-units outputs
output_dir = OUTPUT_ROOT.joinpath("tables")                         # results/tables/ (runs locally, NAS mounted)
tus_table = tu_dir.joinpath("E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")                  # 02-transcriptional-units/01-run-opdetect.py
scores_table = tu_dir.joinpath(f"{strain}-RBS-PROMOTER-SCORES.tsv.gz")             # 02-transcriptional-units/03-score-rbs-promoters.py
output = output_dir.joinpath("NILS08-CBASS-FIGURE-TABLES.xlsx")

anchor_gene = "NILS08-contig_1_3362"   # SAVED; the TU containing it is plotted
# Display only (no effect on any value): window includes the predicted HNH promoter (TSS at -36)
flank_upstream, flank_downstream = 250, 100

# Short names used in the figure (DefenseFinder / Bakta annotation)
labels = {"NILS08-contig_1_3361": "HNH", "NILS08-contig_1_3362": "SAVED", "NILS08-contig_1_3363": "cyclase",
          "NILS08-contig_1_3364": "ThiF", "NILS08-contig_1_3365": "JAB"}


# Conditions shown (merged condition bedgraphs, {strain}-{medium}-{phase}, as OpDetect): the three conditions of the
# uncoupling in the condition means (04-check-cbass-correlations.R): LB 20 C exponential (the operon low, JAB flat),
# LB + NaCl overnight (SAVED-cyclase-ThiF up without HNH and JAB), M9 glucose overnight (HNH to ThiF up, JAB down)
tracks = [("M2", "Expo", "LB 20°C, exponential"), ("M4", "ON", "LB + NaCl, overnight"), ("M7", "ON", "M9 glucose, overnight")]

# Transitions in gene coordinates (nt within the gene), measured from the coverage (not literature):
# HNH-SAVED: range of the steepest coverage fall (40-bp log2 change) across runs and merged conditions,
#            84 to 336 nt into SAVED
# ThiF-JAB: from the start of the coverage trough (coverage below half of the local 301-bp median baseline
#           in 11/12 conditions, ThiF nt 1652) to the ThiF stop codon
transitions = [("HNH-SAVED", "SAVED", 84, 336), ("ThiF-JAB", "ThiF", 1652, 1752)]

# Same as 03: OSTIR default anti-SD (Roots et al. 2021) searched in the 20 nt upstream of the start
# codon (Ma, Campbell & Karlin 2002); here only used to locate the SD site shown in the figure
anti_sd = "ACCUCCUUA"
sd_window = 20

# Functions --------------------------------------------------------------------

def load_fasta(path):
    """
    Returns a dict contig -> sequence (upper case).
    """
    seqs, name = {}, None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def load_cds(gff_path):
    """
    Returns the CDS of a Bakta GFF3 as a dict locus tag -> (Chr, Start, End, Strand, product).
    """
    cds = {}
    with open(gff_path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) != 9 or fields[2] != "CDS":
                continue
            attributes = dict(a.split("=", 1) for a in fields[8].split(";") if "=" in a)
            cds[attributes["locus_tag"]] = (fields[0], int(fields[3]), int(fields[4]), fields[6], attributes.get("product", "").replace("%2C", ","))
    return cds


def revcomp(seq):
    # Bio rather than str.maketrans("ACGT", "TGCA"): it handles lowercase and the IUPAC ambiguity codes, which the hand
    # written table passed through unchanged
    return str(Seq(seq).reverse_complement())


def shine_dalgarno(genome, chrom, start, end, strand):
    """
    Best duplex between the 20 nt upstream of the start codon and the anti-SD.
    Returns (sd_start, sd_end, sd_seq) in genome coordinates (1-based, inclusive).
    """
    if strand == "+":
        window, offset = genome[chrom][start - 1 - sd_window:start - 1], start - sd_window
    else:
        window, offset = revcomp(genome[chrom][end:end + sd_window]), None
    duplex = RNA.duplexfold(window.replace("T", "U"), anti_sd)
    left = duplex.structure.split("&")[0]
    paired = [k for k, c in zip(range(duplex.i - len(left) + 1, duplex.i + 1), left) if c == "("]
    first, last = paired[0], paired[-1]   # 1-based positions in the window
    sd_seq = window[first - 1:last]
    if strand == "+":
        return offset + first - 1, offset + last - 1, sd_seq
    return end + sd_window - last + 1, end + sd_window - first + 1, sd_seq


# Build the tables -------------------------------------------------------------

genome = load_fasta(genome_dir / strain / f"{strain}.fasta")
cds = load_cds(genome_dir / strain / f"{strain}-bakta" / f"{strain}.gff3")

tu = pl.read_csv(tus_table, separator="\t").filter(pl.col("reference") == strain, pl.col("genes").str.contains(anchor_gene + r"(,|$)"))
assert tu.height == 1, f"Well, expected one TU containing {anchor_gene}, found {tu.height}"
tu_genes = tu["genes"][0].split(",")
assert all(g in labels for g in tu_genes), f"Well, the TU has genes without a figure label: {tu_genes}"
print(f"{tu['tu_id'][0]}: {' -> '.join(labels[g] for g in tu_genes)}")

genes = pl.DataFrame([{"gene": labels[g], "Geneid": g, "Chr": cds[g][0], "Start": cds[g][1], "End": cds[g][2], "Strand": cds[g][3], "product": cds[g][4]} for g in tu_genes])
gene_coord = {r["gene"]: r for r in genes.iter_rows(named=True)}

chrom = genes["Chr"][0]
locus = pl.DataFrame({"contig": [chrom], "start": [genes["Start"].min() - flank_upstream], "end": [genes["End"].max() + flank_downstream], "tu_id": [tu["tu_id"][0]]})

scores = pl.read_csv(scores_table, separator="\t").filter(pl.col("Geneid").is_in(tu_genes))
assert scores.height == len(tu_genes) and scores["ostir_tir"].is_not_null().all(), f"Well, missing OSTIR scores for some TU genes in {scores_table.name}"
tir = {g: (t, p) for g, t, p in scores.select("Geneid", "ostir_tir", "ostir_tir_percentile").iter_rows()}

sd_rows = []
for g in genes.iter_rows(named=True):
    sd_start, sd_end, sd_seq = shine_dalgarno(genome, g["Chr"], g["Start"], g["End"], g["Strand"])
    start_codon = genome[g["Chr"]][g["Start"] - 1:g["Start"] + 2] if g["Strand"] == "+" else revcomp(genome[g["Chr"]][g["End"] - 3:g["End"]])
    sd_rows.append({"gene": g["gene"], "start_codon": start_codon, "sd_start": sd_start, "sd_end": sd_end, "sd_seq": sd_seq,
                    "spacing_to_start": (g["Start"] - sd_end - 1) if g["Strand"] == "+" else (sd_start - g["End"] - 1),
                    "ostir_tir": tir[g["Geneid"]][0], "ostir_tir_percentile": tir[g["Geneid"]][1]})
sd_sites = pl.DataFrame(sd_rows)

transitions_table = pl.DataFrame([{"label": label, "from": gene_coord[gene]["Start"] + a - 1, "to": gene_coord[gene]["Start"] + b - 1,
                                   "definition": f"{gene} nt {a}-{b}"} for label, gene, a, b in transitions])
plateau_gene = "cyclase"   # the coverage of each track is shown relative to its median over this gene (the middle of the
                           # SAVED-cyclase-ThiF module, away from both transitions)
core_gene = genes.filter(pl.col("gene") == plateau_gene)
assert core_gene.height == 1, f"Well, {plateau_gene} is not a gene of the TU"
core_windows = pl.DataFrame({"from": [core_gene["Start"][0]], "to": [core_gene["End"][0]], "definition": [f"{plateau_gene} CDS"]})

# Mark, for each transition, the SD site closest to it (distance 0 if the site lies within the transition)
def distance(site_start, site_end, t_from, t_to):
    return max(t_from - site_end, site_start - t_to, 0)

closest = {}
for label, t_from, t_to in transitions_table.select("label", "from", "to").iter_rows():
    d = [distance(a, b, t_from, t_to) for a, b in sd_sites.select("sd_start", "sd_end").iter_rows()]
    closest[sd_sites["gene"][d.index(min(d))]] = label
sd_sites = sd_sites.with_columns(pl.col("gene").replace_strict(closest, default=None).alias("at_transition"))
assert sd_sites["at_transition"].drop_nulls().n_unique() == transitions_table.height, "Well, two transitions share the same closest SD site"

tracks_table = pl.DataFrame([{"order": order, "track": f"{strain}-{medium}-{phase}", "medium": medium, "phase": phase, "label": label}
                             for order, (medium, phase, label) in enumerate(tracks, start=1)])

# Write the workbook -----------------------------------------------------------

with pl.Config(tbl_width_chars=200, tbl_cols=10):
    for name, table in [("locus", locus), ("tracks", tracks_table), ("genes", genes), ("sd_sites", sd_sites), ("transitions", transitions_table), ("core_windows", core_windows)]:
        print(name); print(table)

import xlsxwriter
output_dir.mkdir(parents=True, exist_ok=True)
with xlsxwriter.Workbook(output) as workbook:
    for name, table in [("locus", locus), ("tracks", tracks_table), ("genes", genes), ("sd_sites", sd_sites), ("transitions", transitions_table), ("core_windows", core_windows)]:
        table.write_excel(workbook=workbook, worksheet=name, autofit=True)
print(f"written {output.name}")
