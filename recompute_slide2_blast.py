#!/usr/bin/env python3
"""Run a local BLASTp comparison of project sequences with four curated references."""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--queries", type=Path, required=True)
    parser.add_argument("--references", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    for executable in ("makeblastdb", "blastp"):
        if shutil.which(executable) is None:
            raise SystemExit(f"{executable} is required; create the Conda environment from environment.yml")
    args.outdir.mkdir(parents=True, exist_ok=True)
    raw = args.outdir / "slide2_blastp_all_hits.tsv"
    with tempfile.TemporaryDirectory(prefix="candida_slide2_blast_") as tmp:
        db = Path(tmp) / "reference_db"
        subprocess.run(["makeblastdb", "-in", str(args.references), "-dbtype", "prot",
                        "-parse_seqids", "-out", str(db)], check=True, capture_output=True, text=True)
        subprocess.run(["blastp", "-query", str(args.queries), "-db", str(db),
                        "-evalue", "1000", "-max_target_seqs", "4", "-seg", "yes",
                        "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore",
                        "-out", str(raw)], check=True)
    names = ["query", "reference", "percent_identity", "alignment_aa", "query_aa",
             "reference_aa", "evalue", "bit_score"]
    if raw.stat().st_size:
        hits = pd.read_csv(raw, sep="\t", names=names)
        hits["query_coverage_pct"] = 100 * hits.alignment_aa / hits.query_aa
        hits = hits.sort_values(["query", "bit_score", "evalue"], ascending=[True, False, True])
        hits.to_csv(args.outdir / "slide2_blastp_all_hits.tsv", sep="\t", index=False)
        best = hits.drop_duplicates("query", keep="first")
    else:
        best = pd.DataFrame(columns=names + ["query_coverage_pct"])
    best.to_csv(args.outdir / "slide2_blastp_best_hit.tsv", sep="\t", index=False)
    print(f"BLASTp complete: {len(best)} query sequences with a hit among four curated references.")


if __name__ == "__main__":
    main()
