#!usr/bin/env python
# -*- coding: utf-8

from pathlib import Path
from collections import defaultdict

import Bio.SeqIO.FastaIO as FastaIO

# Config ====================================================================

sra_dir = "/data/sra"
seq_dir = "/data/seq/transcriptomics"
proj_dir = "/data/projects"
tmp_dir = "/data/scratch" 
project = "defense-regulation"

# Begin E. coli RNA-seq ===== 
dataset = "e.coli-defenses"
databases = ["IAI46", "ECOR-44", "ECOR-46", "NILS19", "NILS44", "381A", "536", "BDX03", "LM33", "BE", "BL21", "BW25113", "ECOR-49", "NILS04", "NILS08"] 
#databases = ["PANGENOME-15-STRAINS"]
#databases = ["HUMAN-REFERENCE"]
# End E. coli RNA-seq ===== 

# Define the targets ===========================================================

TARGETS = []
DB_DICT = defaultdict()

for database in databases:
    accessions = Path(f"{seq_dir}/{dataset}/{database}.list").read_text().splitlines()
    addendum = Path(f"{seq_dir}/{dataset}/{database}.list.addendum") # include samples after strain re-assignment
    if addendum.exists():
        addendum_accessions = addendum.read_text().splitlines()
        accessions.extend(addendum_accessions)
    DB_DICT.update({database: accessions})
    for accession in accessions:
        TARGETS.append(f"{seq_dir}/{dataset}/{accession}/{accession}-download.done")
        TARGETS.append(f"{seq_dir}/{dataset}/{accession}/{accession}-qc.done")
        TARGETS.append(f"{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-alignment.done")
        TARGETS.append(f"{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-featurecounts.done")
    TARGETS.append(f"{proj_dir}/{project}/{dataset}/{database}-feature-counts-summary.done") # FIXME Has to be run after otherwise some samples may be missed (lack of dependency) 

# Rule all ====================================================

print("Starting snakemake")
rule all:
    input: TARGETS

# Include the required rules ===================================================

include: 'transcriptomics-rules-coli.smk'
