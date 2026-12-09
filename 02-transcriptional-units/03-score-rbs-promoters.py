#!/usr/bin/env python
# -*- coding: utf-8

"""
The goal of this script is to score, for every CDS of a strain, the translation initiation signal
and the strongest upstream sigma70 promoter.

Usage: python 03-score-rbs-promoters.py STRAIN

Scores:
  - duplex dG      : best duplex between the 20 nt upstream of the start codon and the 16S rRNA
                     anti-Shine-Dalgarno (ViennaRNA duplexfold), with the predicted SD site
  - OSTIR TIR      : translation initiation rate from OSTIR (open-source RBS Calculator; Roots et al. 2021),
                     which also accounts for mRNA structure, spacing and standby site, and its
                     percentile among all CDS of the strain (100 = strongest)
  - promoter Tx    : strongest sigma70 promoter predicted by the Salis Lab Promoter Calculator
                     (LaFleur et al. 2022) with its TSS within promoter_upstream bp upstream of the start codon

The Promoter Calculator is slow (~6 s per gene on one core); by default it is run on TU-leading
genes only (OpDetect TU map, 01-run-opdetect.py); set promoter_scope = "all" to score every CDS,
or "none" to skip it (translation scores only, a few seconds per strain).

Output:
  - {STRAIN}-RBS-PROMOTER-SCORES.tsv.gz : one row per CDS
"""

# Imports ----------------------------------------------------------------------

import gzip
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

from Bio.Seq import Seq

import polars as pl
import RNA                                                        # ViennaRNA python bindings
from ostir import run_ostir                                       # needs the ViennaRNA command-line tools
from promoter_calculator.wrapper import promoter_calculator       # pip install git+https://github.com/barricklab/promoter-calculator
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

warnings.filterwarnings("ignore")

# Config -----------------------------------------------------------------------

genome_dir = GENOMES_DIR      # {strain}/{strain}-bakta/{strain}.gff3
output_dir = SERVER_DIR.joinpath("transcriptional-units/results")
tus_table = output_dir.joinpath("E.COLI-SUMMARY-OPDETECT-TUS.tsv.gz")

threads = 96
# 3' end of the E. coli 16S rRNA, OSTIR's default anti-SD (Ecoli_anti_Shine_Dalgarno = 'ACCTCCTTA';
# Roots et al. 2021, J Open Source Softw 6:3362; RBS Calculator, Salis et al. 2009, Nat Biotechnol 27:946)
anti_sd = "ACCUCCUUA"
# Duplex searched in the 20 nt upstream of the start codon (Ma, Campbell & Karlin 2002, J Bacteriol 184:5733)
sd_window = 20
# Covers OSTIR's folding window of +/-35 nt around the start codon (cutoff = 35 in ostir_factory.py;
# Roots et al. 2021); sequence beyond 35 nt is not used by OSTIR, so the value only needs to be >= 35.
ostir_flank = 50
# 93-95% of experimentally mapped E. coli TSSs lie within 300 bp of the start codon of their first gene
# (RegulonDB PromoterSet, median 58 bp; Salgado et al. 2024); TSSs are searched in that window.
promoter_upstream = 300
# The Promoter Calculator scores each TSS from -65 (UP element) to +20 (initial transcribed region)
# (LaFleur, Hossain & Salis 2022, Nat Commun 13:5159; spans read from the tool's output), so the window
# extends 65 bp beyond the furthest TSS and 20 bp downstream of the start codon.
promoter_context = 65
promoter_downstream = 20
promoter_scope = "tu_leading"   # "tu_leading", "all" or "none"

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
    Returns the CDS of a Bakta GFF3 as a list of dicts.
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
            rows.append({"Chr": fields[0], "Start": int(fields[3]), "End": int(fields[4]), "Strand": fields[6],
                         "Geneid": attributes["locus_tag"], "gene_name": attributes.get("gene", ""),
                         "product": attributes.get("product", "").replace("%2C", ",")})
    return rows


def init_worker(sequences):
    """
    Makes the genome available to the worker processes (works with fork and spawn).
    """
    global genome
    genome = sequences


def revcomp(seq):
    # Bio rather than str.maketrans("ACGT", "TGCA"): it handles lowercase and the IUPAC ambiguity codes, which the hand
    # written table passed through unchanged
    return str(Seq(seq).reverse_complement())


def upstream_sequence(genome, gene, up, down):
    """
    Sequence from `up` nt upstream to `down` nt downstream of the start codon's first base, in the
    gene's orientation; None if it runs off the contig (no wrapping).
    """
    chrom = genome[gene["Chr"]]
    if gene["Strand"] == "+":
        a, b = gene["Start"] - 1 - up, gene["Start"] - 1 + down
        return chrom[a:b] if a >= 0 and b <= len(chrom) else None
    a, b = gene["End"] - down, gene["End"] + up
    return revcomp(chrom[a:b]) if a >= 0 and b <= len(chrom) else None


def score_translation(gene):
    """
    Duplex dG (with SD site position relative to the start codon) and OSTIR for one gene.
    """
    ctx = upstream_sequence(genome, gene, ostir_flank, ostir_flank)
    res = {"Geneid": gene["Geneid"]}
    if ctx is None:
        return res
    res["start_codon"] = ctx[ostir_flank:ostir_flank + 3]
    window = ctx[ostir_flank - sd_window:ostir_flank]
    duplex = RNA.duplexfold(window.replace("T", "U"), anti_sd)
    left = duplex.structure.split("&")[0]
    paired = [k for k, c in zip(range(duplex.i - len(left) + 1, duplex.i + 1), left) if c == "("]
    if paired:
        res.update({"sd_seq": window[paired[0] - 1:paired[-1]], "sd_spacing": sd_window - paired[-1], "dG_duplex": round(duplex.energy, 2)})
    hits = [r for r in run_ostir(ctx, start=ostir_flank + 1, end=ostir_flank + 1, threads=1) if r["start_position"] == ostir_flank + 1]
    if hits:
        res.update({"ostir_tir": round(hits[0]["expression"], 1), "ostir_dG_rRNA_mRNA": hits[0]["dG_rRNA:mRNA"],
                    "ostir_dG_mRNA": hits[0]["dG_mRNA"], "ostir_sd_spacing": hits[0]["RBS_distance_bp"]})
    return res


def score_promoter(gene):
    """
    Strongest forward-strand promoter with its TSS within promoter_upstream bp upstream of the start codon.
    """
    up = promoter_upstream + promoter_context
    seq = upstream_sequence(genome, gene, up, promoter_downstream)
    res = {"Geneid": gene["Geneid"]}
    if seq is None:
        return res
    best = None
    for p in promoter_calculator(seq, threads=1, verbosity=0):
        tss = p.TSS - up                      # position of the TSS relative to the first base of the start codon
        if p.strand == "+" and -promoter_upstream <= tss <= 0 and (best is None or p.Tx_rate > best.Tx_rate):
            best, best_tss = p, tss
    if best is not None:
        res.update({"promoter_tx_rate": round(float(best.Tx_rate), 1), "promoter_tss_to_start": best_tss,
                    "promoter_hex35": best.hex35, "promoter_hex10": best.hex10})
    return res


if __name__ == "__main__":

    # Score the genes --------------------------------------------------------------

    assert len(sys.argv) == 2, "Usage: python 03-score-rbs-promoters.py STRAIN"
    strain = sys.argv[1]
    genome = load_fasta(genome_dir / strain / f"{strain}.fasta")
    genes = load_cds(genome_dir / strain / f"{strain}-bakta" / f"{strain}.gff3")
    table = pl.DataFrame(genes).with_columns(pl.lit(strain).alias("reference"))

    leading = set()
    if tus_table.exists():
        leading = set(pl.read_csv(tus_table, separator="\t").filter(pl.col("reference") == strain)["leading_gene"])
    table = table.with_columns(pl.col("Geneid").is_in(leading).alias("tu_leading") if leading else pl.lit(None).alias("tu_leading"))
    assert promoter_scope != "tu_leading" or leading, f"Well, no TU map for {strain} in {tus_table.name}; run 01 first or set promoter_scope = 'all'"
    promoter_genes = {"all": genes, "tu_leading": [g for g in genes if g["Geneid"] in leading], "none": []}[promoter_scope]
    print(f"{strain}: {len(genes)} CDS, promoter scoring on {len(promoter_genes)} ({promoter_scope})")

    with Pool(threads, initializer=init_worker, initargs=(genome,)) as pool:
        translation = pl.DataFrame(pool.map(score_translation, genes, chunksize=20))
        print("  translation initiation scored")
        promoters = pl.DataFrame(pool.map(score_promoter, promoter_genes, chunksize=4)) if promoter_genes else pl.DataFrame(schema={"Geneid": pl.String})
        print("  promoters scored")

    table = table.join(translation, on="Geneid", how="left").join(promoters, on="Geneid", how="left")
    table = table.with_columns((pl.col("ostir_tir").rank("average") / pl.col("ostir_tir").count() * 100).round(1).alias("ostir_tir_percentile"))
    assert table.height == len(genes), "Well, the joins duplicated or lost genes"

    # Write the output -------------------------------------------------------------

    with gzip.open(output_dir / f"{strain}-RBS-PROMOTER-SCORES.tsv.gz", "wb") as handle:
        table.select("reference", pl.exclude("reference")).write_csv(handle, separator="\t")
    print(f"  written {strain}-RBS-PROMOTER-SCORES.tsv.gz")
