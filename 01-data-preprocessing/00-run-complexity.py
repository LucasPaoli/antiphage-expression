#!/usr/bin/env python
# -*- coding: utf-8

"""
The goal of this script is to measure the library complexity of every Picard-T run from its per-run coverage, the
-bga bedgraphs on the NAS (coverage/bedgraphs/{strain}/{run}.bedgraph.gz): the share of the total depth (depth x
positions) carried by the top 1% of positions. A low-complexity library has most of its reads stacked on few
positions (PCR duplicates, or a few transcripts dominating), so its gene-level values rest on few independent
molecules. The large tables are read here (polars, several files at once); 00-run-complexity.R proposes the quality
flags for the curation Sheet from this table, with its summaries and figure.

Runs already in the output with an unchanged bedgraph (same size and modification time) are not read again, so that a
rerun after new runs only reads those. Not part of run-all.R:
  python 01-data-preprocessing/00-run-complexity.py [workers]
  Rscript 01-data-preprocessing/00-run-complexity.R

Output:
  - RUN-COMPLEXITY-BEDGRAPHS.tsv : strain, run_accession, top_share, mean_depth, positions, file size and modification time
"""

# Imports ----------------------------------------------------------------------

import glob
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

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

coverage_dir = SERVER_DIR.joinpath("coverage/bedgraphs")   # {strain}/{run}.bedgraph.gz (bedtools genomecov -bga)
top_fraction = 0.01                                        # the top 1% of positions
workers = int(sys.argv[1]) if len(sys.argv) > 1 else min(8, os.cpu_count() or 1)   # files read at once
output = OUTPUT_ROOT.joinpath("tables/RUN-COMPLEXITY-BEDGRAPHS.tsv")

# Functions --------------------------------------------------------------------

def complexity(file):
    """
    Share of the total depth on the top_fraction of positions, mean depth and number of positions of a -bga bedgraph:
    positions per depth value, then the positions taken from the highest depth down until top_fraction of all positions.
    """
    per_depth = (pl.read_csv(file, separator="\t", has_header=False, new_columns=["chr", "start", "end", "depth"],
                             schema_overrides={"chr": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "depth": pl.Float64})
                   .group_by("depth").agg((pl.col("end") - pl.col("start")).sum().alias("positions"))
                   .sort("depth", descending=True))
    total_positions = per_depth["positions"].sum()
    n_top = top_fraction * total_positions
    taken = (pl.lit(n_top) - (pl.col("positions").cum_sum() - pl.col("positions"))).clip(0, None)
    stats = per_depth.with_columns(taken=pl.min_horizontal(pl.col("positions"), taken)).select(
        top=(pl.col("depth") * pl.col("taken")).sum(), total=(pl.col("depth") * pl.col("positions")).sum())
    return {"top_share": stats["top"][0] / stats["total"][0], "mean_depth": stats["total"][0] / total_positions,
            "positions": total_positions}


def measure(item):
    strain, run, file, size, mtime = item
    return {"strain": strain, "run_accession": run, **complexity(file), "file_size": size, "file_mtime": mtime}

# Main -------------------------------------------------------------------------

if __name__ == "__main__":
    files = sorted(coverage_dir.glob("*/*.bedgraph.gz"))
    items = [(f.parent.name, f.name.removesuffix(".bedgraph.gz"), str(f), f.stat().st_size, int(f.stat().st_mtime)) for f in files]
    print(f"{len(items)} bedgraphs in {coverage_dir}")

    # Runs already measured from the same file
    done = pl.read_csv(output, separator="\t") if output.exists() else None
    if done is not None:
        current = pl.DataFrame({"strain": [i[0] for i in items], "run_accession": [i[1] for i in items],
                                "file_size": [i[3] for i in items], "file_mtime": [i[4] for i in items]})
        done = done.join(current, on=["strain", "run_accession", "file_size", "file_mtime"], how="semi")
        known = set(zip(done["strain"], done["run_accession"]))
        items = [i for i in items if (i[0], i[1]) not in known]
        print(f"{done.height} runs unchanged since the last run, {len(items)} to read")

    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = []
        for k, row in enumerate(pool.map(measure, items, chunksize=1), start=1):
            rows.append(row)
            if k % 25 == 0 or k == len(items):
                print(f"  {k}/{len(items)}", flush=True)

    table = pl.DataFrame(rows, schema={"strain": pl.Utf8, "run_accession": pl.Utf8, "top_share": pl.Float64, "mean_depth": pl.Float64,
                                       "positions": pl.Int64, "file_size": pl.Int64, "file_mtime": pl.Int64})
    if done is not None:
        table = pl.concat([done.select(table.columns), table])
    output.parent.mkdir(parents=True, exist_ok=True)
    table.sort(["strain", "run_accession"]).write_csv(output, separator="\t")
    print(f"{table.height} runs in {output}")
