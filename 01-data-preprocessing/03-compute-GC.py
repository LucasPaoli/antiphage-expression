#!/usr/bin/env python
# -*- coding: utf-8

"""
The goal of this script is to compute the GC content of every gene of both datasets (sequence analysis kept in Python),
for the analyses that bin genes by GC content (H-NS-silenced AT-rich genes):
  - Picard-T: the CDS sequences of each strain's Bakta annotation ({strain}/{strain}.ffn, one record per gene, id =
    locus tag), with gene names and products from the Bakta table ({strain}/{strain}-bakta/{strain}.tsv; CDS only)
  - iModulons: the CDS sequences of each compendium's NCBI assembly ({species}/{assembly}/{assembly}.fna, one record
    per CDS), matched to the iModulons gene ids of the GFF table by protein id (as in data-process-imodulons.R),
    or by locus tag otherwise
Only the standard library and Biopython are used, so that it runs in any environment with Biopython.

Output:
  - GENE-GC.tsv.gz : dataset, genome, Geneid, gene_name, product, gc (GC fraction of the gene)
    (genome = strain for Picard-T, compendium reference for iModulons; Geneid = locus tag / im_gene_id)
"""

# Imports ----------------------------------------------------------------------

import csv
import gzip
import re
from collections import Counter
from pathlib import Path
from statistics import median

from Bio import SeqIO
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


DERIVED_ROOT = Path(os.environ.get("REVISIONS_DERIVED", repository_root().parent.joinpath("data")))   # default: data/ next to the repository (00-utilities derived_root)

# Config -----------------------------------------------------------------------

# Genomes
ecoli_genomes_dir = DATA_ROOT.joinpath("genomes/ecoli-references")         # {strain}/{strain}.ffn and {strain}/{strain}-bakta/{strain}.tsv
imodulons_genomes_dir = DATA_ROOT.joinpath("genomes/imodulons-references")  # {species}/{assembly}/{assembly}.fna (CDS)

# iModulons gene ids and names (RNA-seq data folder)
gff_table = DATA_ROOT.joinpath("transcriptomics/imodulons/IMODULONS-SUMMARY-GFFs.tsv.gz")   # data-process-imodulons.R

output = DERIVED_ROOT.joinpath("processed/GENE-GC.tsv.gz")   # 00-utilities gene_gc_table

# Functions --------------------------------------------------------------------

def gc(seq):
    """
    GC fraction of a nucleotide sequence.
    """
    seq = seq.upper()
    return (seq.count("G") + seq.count("C")) / max(len(seq), 1)


def bakta_cds(strain_dir):
    """
    Locus tag -> (gene name, product) of the CDS of a Bakta table (comment lines start with "# ", header "#Sequence Id").
    """
    strain = strain_dir.name
    with open(strain_dir / f"{strain}-bakta" / f"{strain}.tsv") as handle:
        rows = csv.DictReader((l for l in handle if not l.startswith("# ")), delimiter="\t", quoting=csv.QUOTE_NONE)
        return {r["Locus Tag"]: (r["Gene"], r["Product"]) for r in rows if r["Type"] == "cds"}


def value(x):
    """
    Missing values of the R tables ("NA" or empty) as empty strings.
    """
    return "" if x in (None, "NA") else x


# Picard-T ---------------------------------------------------------------------

genes = []   # (dataset, genome, Geneid, gene_name, product, gc)
for path in sorted(p for p in ecoli_genomes_dir.glob("*/*.ffn") if p.stem == p.parent.name):   # {strain}/{strain}.ffn
    strain = path.parent.name
    annotation = bakta_cds(path.parent)   # CDS only (the .ffn also has the RNA genes)
    strain_genes = [("Picard-T", strain, r.id, *annotation[r.id], gc(str(r.seq))) for r in SeqIO.parse(path, "fasta") if r.id in annotation]
    genes += strain_genes
    print(f"Picard-T {strain}: {len(strain_genes)} CDS with GC")

# iModulons --------------------------------------------------------------------

by_protein, by_locus = {}, {}   # (genome, protein id or locus tag) -> GC
for path in sorted(p for p in imodulons_genomes_dir.glob("*/*/*.fna") if p.stem == p.parent.name):   # {species}/{assembly}/{assembly}.fna
    genome = path.parts[-3]
    for record in SeqIO.parse(path, "fasta"):
        tags = dict(re.findall(r"\[(\w+)=([^\]]*)\]", record.description))
        g = gc(str(record.seq))
        if "protein_id" in tags:
            by_protein.setdefault((genome, tags["protein_id"]), g)
        if "locus_tag" in tags:
            by_locus.setdefault((genome, tags["locus_tag"]), g)

seen, n_genes, n_with_gc = set(), Counter(), Counter()
with gzip.open(gff_table, "rt") as handle:
    for r in csv.DictReader(handle, delimiter="\t"):
        genome, gene = r["reference"], value(r["im_gene_id"])
        if not gene or (genome, gene) in seen:
            continue
        seen.add((genome, gene))
        n_genes[genome] += 1
        g = by_protein.get((genome, value(r["protein"])), by_locus.get((genome, gene)))
        if g is not None:
            n_with_gc[genome] += 1
            genes.append(("iModulons", genome, gene, value(r["gene_name"]), value(r["gene_product"]), g))

for genome in sorted(n_genes):
    print(f"iModulons {genome}: {n_with_gc[genome]} of {n_genes[genome]} genes with GC")

# Write the output -------------------------------------------------------------

for (dataset, genome), gcs in sorted({k: [g[5] for g in genes if g[:2] == k] for k in {g[:2] for g in genes}}.items()):
    print(f"{dataset} {genome}: median GC {median(gcs):.3f}")
missing = sorted(set(n_genes) - set(n_with_gc))
if missing:
    print(f"no sequence for: {missing}")
with gzip.open(output, "wt", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["dataset", "genome", "Geneid", "gene_name", "product", "gc"])
    writer.writerows(genes)
print(f"written {output.name}")
