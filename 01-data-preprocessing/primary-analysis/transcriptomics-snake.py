#!usr/bin/env python
# -*- coding: utf-8

from pathlib import Path
from collections import defaultdict

import Bio.SeqIO.FastaIO as FastaIO

# Config ====================================================================
# The paths and the strain list live in config.yaml, so the rules below are the same on every branch

configfile: "config.yaml"

sra_dir = config["sra_dir"]
seq_dir = config["seq_dir"]
proj_dir = config["proj_dir"]
tmp_dir = config["tmp_dir"]
project = config["project"]

# Begin E. coli RNA-seq =====
dataset = config["dataset"]
databases = config["databases"]
# the pangenome and the human reference were run the same way, as databases: ["PANGENOME-15-STRAINS"] and
# databases: ["HUMAN-REFERENCE"] in config.yaml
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
