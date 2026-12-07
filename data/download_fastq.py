#!/usr/bin/env python
"""
Download the TAMIPAMI paper FASTQs (NCBI BioProject PRJNA1298332) and name them as the benchmark scripts expect.

The names in data/metadata/experiments.csv columns cont1, cont2, exp1 and exp2 are the file names the scripts use
(for example AmaTnpB_R1_001.fastq.gz); the columns ending in _sra give the SRA names (SRR34761002_1.fastq.gz). This script
downloads each SRR once with the SRA Toolkit and writes the local names into data/fastq/.

data/metadata/extra_files.csv lists files that no experiment uses but a benchmark reads (RTW554 control 2, SRR34761010,
which null_control/ examines). They are downloaded too.

Usage (needs prefetch and fasterq-dump on PATH; ~1.5 GB):
    python data/download_fastq.py            # print what would be done
    python data/download_fastq.py --run      # download
    python data/download_fastq.py --run --only AmaTnpB LbCas12a
    python data/download_fastq.py --run --only RTW554_control_2
"""
import argparse
import gzip
import shutil
import subprocess
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "fastq"


def pairs(meta: pd.DataFrame, only):
    """(local name, sra name) for every file used by the experiments."""
    rows = {}
    for _, r in meta.iterrows():
        if only and r["Enzyme"] not in only and r["Nuclease"] not in only:
            continue
        for col in ("cont1", "cont2", "exp1", "exp2"):
            local, sra = r[col], r[col + "_sra"]
            if isinstance(local, str) and isinstance(sra, str):
                rows[local] = sra
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", action="store_true", help="download (default: only print)")
    ap.add_argument("--only", nargs="*", help="enzymes or nucleases to fetch, as named in experiments.csv or extra_files.csv")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    meta = pd.read_csv(HERE / "metadata" / "experiments.csv", encoding="utf-8-sig")
    only = set(args.only or [])
    wanted = pairs(meta, only)
    extra = pd.read_csv(HERE / "metadata" / "extra_files.csv")
    for _, r in extra.iterrows():
        if not only or r["Enzyme"] in only:
            wanted[r["local"]] = r["sra"]
    srr = sorted({v.split("_")[0] for v in wanted.values()})
    print(f"{len(wanted)} files from {len(srr)} runs: {' '.join(srr)}")
    if not args.run:
        for local, sra in sorted(wanted.items()):
            print(f"  {sra} -> data/fastq/{local}")
        return
    OUT.mkdir(exist_ok=True)
    tmp = OUT / "_sra_tmp"
    tmp.mkdir(exist_ok=True)
    for run in srr:
        subprocess.run(["prefetch", run, "-O", str(tmp)], check=True)
        subprocess.run(["fasterq-dump", str(tmp / run), "--split-files", "--threads", str(args.threads),
                        "--outdir", str(tmp)], check=True)
    for local, sra in wanted.items():
        stem = sra.replace(".fastq.gz", "")
        src = tmp / f"{stem}.fastq"
        with open(src, "rb") as fi, gzip.open(OUT / local, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    shutil.rmtree(tmp)
    print("done:", OUT)


if __name__ == "__main__":
    main()
