#!/usr/bin/env python
# -*- coding: utf-8

"""
The goal of this script is to benchmark the OpDetect TU calls on BW25113 against experimentally
supported RegulonDB transcription units (K-12, release 13.5), for the supplementary material.

It evaluates the same calls as the TU map (full pretrained model, pairs joined only if
co-transcribed in both growth phases, as in 01-run-opdetect.py). E. coli K-12 was part of OpDetect's training data, so
this is not strictly out-of-sample; a check with OpDetect's model trained with E. coli held out
(OpDetect_txid511145) gave near-identical results (pair AUROC 0.917 vs 0.923).

Truth for adjacent same-strand CDS pairs, following OpDetect's own labelling of OperonDB pairs
(Karaji & Pena-Castillo 2025: pairs in the same operon = 1, adjacent genes in different operons = 0,
pairs with a gene absent from the database excluded), using RegulonDB TUs with experimental evidence
codes (EXP; Salgado et al. 2024, Nucleic Acids Res 52:D255):
  - co-transcribed: at least one TU with experimental evidence (EXP) contains both genes
  - boundary: no TU (any evidence) contains both genes, and both genes belong to an EXP TU
RegulonDB genes are matched to the Bakta annotation by gene name (unique names only).

Output:
  - qc-opdetect-benchmark.tsv : pair-level and TU-level metrics
"""

# Imports ----------------------------------------------------------------------

import itertools
from pathlib import Path

import numpy as np
import polars as pl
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

strain = "BW25113"
gff = GENOMES_DIR.joinpath(f"{strain}/{strain}-bakta/{strain}.gff3")
# The server folders, or their copies in the data deposit, as the R scripts resolve them (00-utilities/utilities.R:
# regulondb_tus_candidates, tu_local_candidates). A clone with the deposit and no NAS reads the deposited copies.
regulondb_dir = first_existing("", str(SERVER_DIR.joinpath("transcriptional-units/regulonDB")),
                               str(DATA_ROOT.joinpath("external/regulonDB")),
                               str(DATA_ROOT.joinpath("transcriptomics/regulonDB")))
results_dir = first_existing("", str(SERVER_DIR.joinpath("transcriptional-units/results")),
                             str(DATA_ROOT.joinpath("transcriptional-units")))
min_prob = 0.5  # OpDetect default threshold (Karaji & Pena-Castillo 2025), same as in 01

# Functions --------------------------------------------------------------------

def load_cds(gff_path):
    """
    Returns the CDS of a Bakta GFF3 as a table (Geneid, gene_name, Start, End, Strand).
    """
    rows = []
    with open(gff_path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) != 9 or fields[2] != "CDS":
                continue
            attributes = dict(a.split("=", 1) for a in fields[8].split(";") if "=" in a)
            rows.append((attributes["locus_tag"], attributes.get("gene", ""), int(fields[3]), int(fields[4]), fields[6]))
    return pl.DataFrame(rows, schema=["Geneid", "gene_name", "Start", "End", "Strand"], orient="row")


def auroc(pos, neg):
    """
    Area under the ROC curve (Mann-Whitney), positives expected to score higher.
    """
    ranks = np.concatenate([pos, neg]).argsort().argsort() + 1.0
    return (ranks[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def chain(cds, joined):
    """
    TUs (lists of locus tags in transcription order) from a set of joined adjacent pairs.
    """
    tus, current = [], []
    for g in cds.sort("Start").iter_rows(named=True):
        if current and g["Strand"] == current[-1]["Strand"] and frozenset((current[-1]["Geneid"], g["Geneid"])) in joined:
            current.append(g)
            continue
        if current:
            tus.append(current)
        current = [g]
    tus.append(current)
    return [[g["Geneid"] for g in (tu if tu[0]["Strand"] == "+" else tu[::-1])] for tu in tus]


# Load the data ----------------------------------------------------------------

cds = load_cds(gff)
cds_info = {g["Geneid"]: g for g in cds.iter_rows(named=True)}
names = cds.filter(pl.col("gene_name") != "").group_by("gene_name").agg(pl.col("Geneid"), n=pl.len()).filter(pl.col("n") == 1).explode("Geneid")
name_to_id = dict(names.select("gene_name", "Geneid").iter_rows())

tus_rdb = pl.read_csv(regulondb_dir / "TUSet.tsv", separator="\t", comment_prefix="#", truncate_ragged_lines=True, infer_schema=False, quote_char=None)
assert tus_rdb.width == 11, f"Well, expected 11 columns in TUSet.tsv, found {tus_rdb.width}"
tus_rdb.columns = ["tu_id", "tu_name", "operon_id", "operon_name", "genes", "promoter", "terminators", "evidence", "add_evidence", "confidence", "pmids"]
tus_rdb = tus_rdb.with_columns(pl.col("evidence").fill_null("").str.contains("EXP").alias("exp"), pl.col("genes").str.strip_chars("; ").str.split(";"))

pairs = pl.read_csv(results_dir / "E.COLI-SUMMARY-OPDETECT-PAIRS.tsv.gz", separator="\t").filter(pl.col("reference") == strain, pl.col("adjacent"))
pairs = pairs.group_by("name_up", "name_down").agg(pl.col("prob").min())  # intersection of phases, as in 01

# Truth labels -----------------------------------------------------------------

together_any, together_exp, in_exp_tu = set(), set(), set()
for tu_genes, exp in tus_rdb.select("genes", "exp").iter_rows():
    ids = [name_to_id[g] for g in tu_genes if g in name_to_id]
    for a, b in itertools.combinations(ids, 2):
        together_any.add(frozenset((a, b)))
        if exp:
            together_exp.add(frozenset((a, b)))
    if exp:
        in_exp_tu.update(ids)

def truth(up, down):
    pair = frozenset((up, down))
    if pair in together_exp:
        return "co-transcribed"
    if pair not in together_any and up in in_exp_tu and down in in_exp_tu:
        return "boundary"
    return None

pairs = pairs.with_columns(pl.struct("name_up", "name_down").map_elements(lambda r: truth(r["name_up"], r["name_down"]), return_dtype=pl.String).alias("truth"))
labelled = pairs.filter(pl.col("truth").is_not_null())
print(f"{labelled.filter(pl.col('truth') == 'co-transcribed').height} co-transcribed and {labelled.filter(pl.col('truth') == 'boundary').height} boundary pairs")

# Reference TUs: multi-gene EXP TUs fully matched to BW25113 CDS, in transcription order
reference_tus = []
for tu_genes in tus_rdb.filter(pl.col("exp"))["genes"]:
    if len(tu_genes) < 2 or not all(g in name_to_id for g in tu_genes):
        continue
    ids = [name_to_id[g] for g in tu_genes]
    reference_tus.append(sorted(ids, key=lambda g: cds_info[g]["Start"], reverse=(cds_info[ids[0]]["Strand"] == "-")))

# Metrics ----------------------------------------------------------------------

pos = labelled.filter(pl.col("truth") == "co-transcribed")["prob"].to_numpy()
neg = labelled.filter(pl.col("truth") == "boundary")["prob"].to_numpy()
tp, fn, tn, fp = (pos >= min_prob).sum(), (pos < min_prob).sum(), (neg < min_prob).sum(), (neg >= min_prob).sum()
joined = {frozenset((u, d)) for u, d, p in pairs.select("name_up", "name_down", "prob").iter_rows() if p >= min_prob}
called = chain(cds, joined)
called_sets, leading = {frozenset(t) for t in called}, {t[0] for t in called}
benchmark = pl.DataFrame([{"strain": strain,
                           "n_cotranscribed": len(pos),
                           "n_boundary": len(neg),
                           "auroc": round(auroc(pos, neg), 3),
                           "recall_cotranscribed": round(tp / len(pos), 3),
                           "recall_boundary": round(tn / len(neg), 3),
                           "mcc": round((tp * tn - fp * fn) / np.sqrt(float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))), 3),
                           "n_reference_tus": len(reference_tus),
                           "tu_exact_match": round(np.mean([frozenset(r) in called_sets for r in reference_tus]), 3),
                           "tu_contained": round(np.mean([any(s >= frozenset(r) for s in called_sets) for r in reference_tus]), 3),
                           "tu_leading_gene_is_start": round(np.mean([r[0] in leading for r in reference_tus]), 3)}])
with pl.Config(tbl_width_chars=250, tbl_cols=20):
    print(benchmark)
OUTPUT_ROOT.joinpath("tables").mkdir(parents=True, exist_ok=True)
benchmark.write_csv(OUTPUT_ROOT / "tables" / "qc-opdetect-benchmark.tsv", separator="\t")   # runs locally (NAS mounted)
