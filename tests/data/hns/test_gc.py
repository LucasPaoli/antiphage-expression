#!/usr/bin/env python
# -*- coding: utf-8

"""
The goal of this script is to compute the GC content of each E. coli K-12 gene of the iModulons compendium, from the
gene coordinates of the iModulons GFF table on the K-12 chromosome, for the H-NS knockout analysis
(12-hns-knockouts.R, which bins the genes into GC deciles).

Output:
  - IMODULONS-ECOLI-GENE-GC.tsv : im_gene_id, gene_name, start, end, gc (GC fraction of the gene)
"""

# Imports ----------------------------------------------------------------------

from pathlib import Path

import polars as pl
from Bio import SeqIO

# Config -----------------------------------------------------------------------

data_dir = Path("/home/claude/hns/mock")
gff_table = data_dir / "IMODULONS-SUMMARY-GFFs.tsv.gz"           # data-process-imodulons.R
ecoli_genome = data_dir / "sequences" / "ecoli-genome.fasta"     # downloaded by 09-cerberus-search.py

output = data_dir / "IMODULONS-ECOLI-GENE-GC.tsv"

# Functions --------------------------------------------------------------------

def gc(seq):
    """
    GC fraction of a nucleotide sequence.
    """
    seq = seq.upper()
    return (seq.count("G") + seq.count("C")) / max(len(seq), 1)

# GC content -------------------------------------------------------------------

k12 = str(next(SeqIO.parse(ecoli_genome, "fasta")).seq)   # chromosome: first record

genes = pl.read_csv(gff_table, separator="\t", infer_schema_length=100000, null_values="NA") \
          .filter(pl.col("reference") == "ecoli", pl.col("im_gene_id").is_not_null()) \
          .select("im_gene_id", "gene_name", "start", "end")
assert genes["end"].max() <= len(k12), "Well, some genes end beyond the K-12 chromosome"

genes = genes.with_columns(gc=pl.struct("start", "end").map_elements(lambda r: gc(k12[r["start"] - 1:r["end"]]), return_dtype=pl.Float64))
print(genes.select(n=pl.len(), gc_median=pl.col("gc").median(), gc_min=pl.col("gc").min(), gc_max=pl.col("gc").max()))

genes.write_csv(output, separator="\t")
print(f"written {output.name}")
