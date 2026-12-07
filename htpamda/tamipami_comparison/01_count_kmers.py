#!/usr/bin/env python
"""
Step 1. Count 4-nt PAMs in the lane-split, demultiplexed reads with TAMIPAMI.

Input : htpamda/data/example_demux_by_lane/  (made with `ht_demux ... --per-lane`; see README)
Output: results/counts/counts_by_lane.json
        {sample: {lane: {spacer: {"counts": {PAM: n}, "reads": n, "spacer_detected": n}}}}

Reads are single-end (65 nt forward read; the 10 nt reverse read only carries a barcode), so
TAMIPAMI runs in single-end mode. Counting is done per lane and per spacer so that every later
design (all lanes, lane halves, one spacer) is a sum of these counts.

Usage: PYTHONPATH=/path/to/tamipami python 01_count_kmers.py [--fastq-dir DIR]
"""
import argparse
import json

from kt_lib import ENZYMES, HERE, LANES, ORIENTATION, PAMLEN, HT, SECONDS, SPACERS, TIMEPOINTS, sample_key
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from provenance import record  # noqa: E402
from tamipami.fastq import process


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq-dir", default=HT / "data/example_demux_by_lane")
    ap.add_argument("--out", default=HERE / "results/counts/counts_by_lane.json")
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    pool_of = {s: p for p, s in TIMEPOINTS.values()}

    jobs = {sample_key(): {l: f"expRW086_control_L00{l}_1.fastq.gz" for l in LANES}}
    for enzyme, (_, prefix) in ENZYMES.items():
        for s in SECONDS:
            jobs[sample_key(enzyme, s)] = {
                l: f"{prefix}_pool_{pool_of[s]}_L00{l}_1.fastq.gz" for l in LANES
            }

    out = {}
    for key, lanes in jobs.items():
        out[key] = {}
        for lane, fname in lanes.items():
            out[key][str(lane)] = {}
            for sp, seq in SPACERS.items():
                counts, reads, detected = process(
                    str(args.fastq_dir / fname), None, PAMLEN, seq, ORIENTATION
                )
                out[key][str(lane)][sp] = {"counts": counts, "reads": reads, "spacer_detected": detected}
        total = sum(out[key][str(l)]["SPACER1"]["reads"] for l in LANES)
        print(f"{key:14s} {total:8d} reads")
    args.out.write_text(json.dumps(out))
    print("wrote", args.out)
    record(args.out.parent.parent, __file__)


if __name__ == "__main__":
    main()
