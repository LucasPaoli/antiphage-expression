#!/usr/bin/env python
# -*- coding: utf-8

"""
The goal of this script is to delineate transcription units (TUs) across the E. coli strains with
OpDetect (Karaji & Pena-Castillo 2025, PLoS ONE, doi:10.1371/journal.pone.0329355), using the
pretrained full model without retraining.

OpDetect scores consecutive same-strand gene pairs (probability of co-transcription) from per-base
coverage of up to 6 samples. Practical adaptations, none of which touch the model:
  - OpDetect indexes coverage as a single sequence, so it is run contig by contig
  - contigs shorter than min_contig_len are skipped (small plasmids/fragments; OpDetect also
    needs at least 2 genes on each strand)
  - it takes at most 6 samples, so it is run once per growth phase (Expo, ON); the bedgraphs of
    each phase are discovered from the file names

TUs are chained from adjacent same-strand pairs predicted as co-transcribed (probability >= min_prob)
in both growth phases (intersection): a TU boundary is called where OpDetect predicts no
co-transcription in at least one phase. Strains with a single phase use that phase alone. OpDetect also pairs genes across an opposite-strand gene and
wraps around contig ends; such pairs are flagged (adjacent = False) and never chained.

Outputs:
  - E.COLI-SUMMARY-OPDETECT-PAIRS.tsv.gz : gene pair x growth phase, probability of co-transcription
  - E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz   : one row per TU (genes in transcription order)
"""

# Imports ----------------------------------------------------------------------

import contextlib
import gzip
import io
import json
import glob
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import polars as pl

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

opdetect_dir = SERVER_DIR.joinpath("transcriptional-units/OpDetect")
genome_dir = GENOMES_DIR      # {strain}/{strain}-bakta/{strain}.gff3
coverage_dir = SERVER_DIR.joinpath("coverage/condition-bedgraphs")   # {strain}-{medium}-{phase}.bedgraph.gz (-bga, curated runs merged)
work_dir = SERVER_DIR.joinpath("transcriptional-units/results/work/opdetect")
output_dir = SERVER_DIR.joinpath("transcriptional-units/results")

strains = ["IAI46", "ECOR-44", "ECOR-46", "NILS19", "NILS44", "381A", "536", "BDX03",
           "LM33", "BE", "BL21", "BW25113", "ECOR-49", "NILS04", "NILS08"]
# Growth phases run separately: OpDetect takes at most 6 samples and each phase has 6 media conditions.
phases = ["Expo", "ON"]
# Full pretrained model; the 10 cross-validation fold models are averaged as in OpDetect's own
# prediction script (6_test/test.py, mean of the fold probabilities).
model_name = "OpDetect"

# Design choice: excludes small plasmids and assembly fragments. Helps with OpDetect's own requirement of >= 2 genes on each strand.
min_contig_len = 10_000   # bp

# We use the OpDetect's default decision threshold of 0.5 (Karaji & Pena-Castillo 2025; also 6_test/test.py).
min_prob = 0.5

# Functions --------------------------------------------------------------------

def load_cds(gff_path):
    """
    Returns the CDS of a Bakta GFF3 (Chr, Start, End, Strand, Geneid, gene_name) and the contig lengths.
    """
    rows, lengths = [], {}
    with open(gff_path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) != 9:
                continue
            attributes = dict(a.split("=", 1) for a in fields[8].split(";") if "=" in a)
            if fields[2] == "region":
                lengths[fields[0]] = int(fields[4])
            elif fields[2] == "CDS":
                rows.append((fields[0], int(fields[3]), int(fields[4]), fields[6], attributes["locus_tag"], attributes.get("gene", "")))
    return pl.DataFrame(rows, schema=["Chr", "Start", "End", "Strand", "Geneid", "gene_name"], orient="row"), lengths


def load_depth(bedgraph_path):
    """
    Reads a -bga bedgraph and returns a dict contig -> per-base depth (numpy array).
    """
    bg = pl.read_csv(bedgraph_path, separator="\t", has_header=False, new_columns=["Chr", "start", "end", "depth"],
                     schema_overrides={"Chr": pl.String})
    depth = {}
    for (contig,), tmp in bg.group_by("Chr"):
        tmp = tmp.sort("start")
        assert tmp["start"][0] == 0 and (tmp["start"][1:].to_numpy() == tmp["end"][:-1].to_numpy()).all(), f"Well, {contig} is not contiguous in {bedgraph_path.name} (was it made with -bga?)"
        depth[contig] = np.repeat(tmp["depth"].to_numpy(), (tmp["end"] - tmp["start"]).to_numpy())
    return depth


def prepare_contig(folder, genes, depths, contig):
    """
    Writes OpDetect inputs for one contig: gene_annotation.bed (9 GFF-like columns, locus tag last)
    and one base_cov_{condition} file per condition (contig, 1-based position, depth).
    """
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / "gene_annotation.bed", "w") as handle:
        for g in genes.iter_rows(named=True):
            handle.write(f"{contig}\tBakta\tgene\t{g['Start']}\t{g['End']}\t.\t{g['Strand']}\t.\t{g['Geneid']}\n")
    for condition, depth in depths.items():
        values = depth[contig]
        pl.DataFrame({"Chr": [contig] * len(values), "pos": np.arange(1, len(values) + 1), "depth": values}) \
          .write_csv(folder / f"base_cov_{condition}", separator="\t", include_header=False)


def run_opdetect_preprocessing(folder):
    """
    Runs OpDetect's own integrate.py and process.py (TEST mode, no labels) on one prepared folder.
    """
    for cmd in [[sys.executable, "4_data_process/integrate.py", folder.name, str(folder.parent), "gene_annotation.bed", "base_cov", "NA", str(folder / "data_integrated.pkl")],
                [sys.executable, "4_data_process/process.py", str(folder), "data_integrated.pkl", "data_processed.npz", "TEST", str(folder / "gene_pairs.csv")]]:
        result = subprocess.run(cmd, cwd=opdetect_dir, capture_output=True, text=True)
        assert result.returncode == 0, f"Well, OpDetect failed on {folder.name}:\n{result.stderr[-2000:]}"


def build_model(input_shape):
    """
    Builds the OpDetect network with its published hyperparameters.
    """
    sys.path.insert(0, str(opdetect_dir / "5_train"))
    from model import model
    hyp = json.load(open(opdetect_dir / "5_train" / "hyp.json"))
    with contextlib.redirect_stdout(io.StringIO()):  # OpDetect prints the model summary
        return model(input_shape=input_shape, num_labels=hyp["num_labels"], lstm_units=hyp["lstm_units"], cnn_filters=hyp["cnn_filters"],
                     F=hyp["F"], D=hyp["D"], kernel_size=hyp["kernel_size"], dropout_rate=hyp["dropout_rate"])


def predict(folder):
    """
    Returns OpDetect probabilities for one folder (mean over the 10 fold models).
    """
    data = np.load(folder / "data_processed.npz", allow_pickle=True)["data"]
    X = np.array([data[i, 2] for i in range(len(data))]).astype("float32")
    net = build_model(X.shape[1:])
    probs = []
    for fold in range(10):
        net.load_weights(opdetect_dir / "0_data" / "models" / "versions" / f"{model_name}_best_model__fold_{fold}.keras")
        probs.append(net.predict(X, verbose=0, batch_size=256)[:, 1])
    return pl.DataFrame({"name_up": data[:, 0].astype(str), "name_down": data[:, 1].astype(str), "prob": np.mean(probs, axis=0)})


def chain_tus(cds, joined):
    """
    Chains CDS into TUs: consecutive genes on the same strand are joined when (up, down) is in joined.
    Returns TUs as lists of gene dicts in transcription order.
    """
    tus = []
    for (contig,), genes in cds.group_by("Chr"):
        current = []
        for g in genes.sort("Start", "End").iter_rows(named=True):
            if current and g["Strand"] == current[-1]["Strand"]:
                pair = (current[-1]["Geneid"], g["Geneid"]) if g["Strand"] == "+" else (g["Geneid"], current[-1]["Geneid"])
                if pair in joined:
                    current.append(g)
                    continue
            if current:
                tus.append(current)
            current = [g]
        tus.append(current)
    return [tu if tu[0]["Strand"] == "+" else tu[::-1] for tu in tus]


# Run OpDetect -----------------------------------------------------------------

os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
output_dir.mkdir(parents=True, exist_ok=True)
all_pairs, all_tus = [], []

for strain in strains:
    gff = genome_dir / strain / f"{strain}-bakta" / f"{strain}.gff3"
    if not gff.exists():
        print(f"{strain}: no annotation found, skipped")
        continue
    cds, lengths = load_cds(gff)
    order = {g: i for i, g in enumerate(cds.sort("Chr", "Start", "End")["Geneid"])}
    strain_pairs = []
    for phase in phases:
        bedgraphs = sorted(coverage_dir.glob(f"{strain}-M*-{phase}.bedgraph.gz"))
        if not bedgraphs:
            print(f"{strain} {phase}: no bedgraph, skipped")
            continue
        assert len(bedgraphs) <= 6, f"Well, OpDetect takes at most 6 samples and {strain} has {len(bedgraphs)} {phase} bedgraphs"
        conditions = [b.name.replace(f"{strain}-", "").replace(".bedgraph.gz", "") for b in bedgraphs]
        print(f"{strain} {phase}: {', '.join(conditions)}")
        depths = {c: load_depth(b) for c, b in zip(conditions, bedgraphs)}
        for (contig,), genes in cds.group_by("Chr"):
            n_plus, n_minus = genes.filter(pl.col("Strand") == "+").height, genes.filter(pl.col("Strand") == "-").height
            if lengths[contig] < min_contig_len or n_plus < 2 or n_minus < 2:
                print(f"  {contig}: skipped ({lengths[contig]:,} bp, {genes.height} CDS)")
                continue
            folder = work_dir / f"{strain}_{phase}_{contig}"
            prepare_contig(folder, genes, depths, contig)
            run_opdetect_preprocessing(folder)
            tmp = predict(folder).with_columns(pl.lit(strain).alias("reference"), pl.lit(contig).alias("Chr"), pl.lit(phase).alias("phase"))
            strain_pairs.append(tmp)
            print(f"  {contig}: {tmp.height} pairs")
    if not strain_pairs:
        continue
    pairs = pl.concat(strain_pairs).with_columns(
        adjacent=pl.struct("name_up", "name_down").map_elements(lambda r: abs(order[r["name_up"]] - order[r["name_down"]]) == 1, return_dtype=pl.Boolean))
    all_pairs.append(pairs)

    # TU map: adjacent pairs, joined only if co-transcribed in both phases (lowest probability over phases)
    phase_min = pairs.filter(pl.col("adjacent")).group_by("name_up", "name_down").agg(pl.col("prob").min())
    joined = {(u, d) for u, d, p in phase_min.iter_rows() if p >= min_prob}
    prob_of = {(u, d): p for u, d, p in phase_min.iter_rows()}
    scored_contigs = set(pairs["Chr"])
    rows = []
    for tu in chain_tus(cds.filter(pl.col("Chr").is_in(scored_contigs)), joined):
        internal = [prob_of[(a["Geneid"], b["Geneid"])] for a, b in zip(tu[:-1], tu[1:])]
        rows.append({"reference": strain,
                     "Chr": tu[0]["Chr"],
                     "Strand": tu[0]["Strand"],
                     "Start": min(g["Start"] for g in tu),
                     "End": max(g["End"] for g in tu),
                     "n_genes": len(tu),
                     "leading_gene": tu[0]["Geneid"],
                     "genes": ",".join(g["Geneid"] for g in tu),
                     "gene_names": ",".join(g["gene_name"] or "-" for g in tu),
                     "min_internal_prob": round(min(internal), 3) if internal else None})
    tus = pl.DataFrame(rows).sort("Chr", "Start")
    tus = tus.with_columns((pl.lit(f"{strain}-TU") + pl.int_range(1, tus.height + 1).cast(pl.String).str.zfill(4)).alias("tu_id"))
    all_tus.append(tus)
    print(f"  {strain}: {tus.height} TUs, {tus['n_genes'].mean():.2f} genes per TU")

# Write the outputs ------------------------------------------------------------

pairs = pl.concat(all_pairs).select("reference", "Chr", "phase", "name_up", "name_down", "adjacent", "prob")
tus = pl.concat(all_tus).select("reference", "tu_id", pl.exclude("reference", "tu_id"))
with gzip.open(output_dir / "E.COLI-SUMMARY-OPDETECT-PAIRS.tsv.gz", "wb") as handle:
    pairs.write_csv(handle, separator="\t")
with gzip.open(output_dir / "E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz", "wb") as handle:
    tus.write_csv(handle, separator="\t")
print(f"{pairs.height} pair rows and {tus.height} TUs written")
