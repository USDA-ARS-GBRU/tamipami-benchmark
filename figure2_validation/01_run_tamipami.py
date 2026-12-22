#!/usr/bin/env python
"""
Run TAMIPAMI on the lab's six nucleases (data/metadata/experiments.csv) and save what Figure 2 needs.

For each experiment this reproduces the TAMIPAMI workflow with the Python API (the same calls the CLI makes):
paired reads are merged with BBMerge and the PAM/TAM k-mers next to the spacer are counted (tamipami.fastq.process), a
pamSeqExp object computes the CLR differences, z-scores and Benjamini-Hochberg q-values, and the default selection
(depleted by more than 0.10 at q <= 0.05 above the 50-read detection limit, at most half of the k-mers) is applied.
The selected k-mers are turned into the minimal exact IUPAC set with the CP-SAT solver.

The 5-mer counts are expensive to make (BBMerge on about 1.5 GB of FASTQ). They are cached in
downsampling/results/counts_5mer.json, which this script reuses when it matches experiments.csv; otherwise it
recounts from data/fastq (needs bbmerge.sh on PATH, see ../environment.yml) and writes its own cache.

Usage (from the repository root):
    python figure2_validation/01_run_tamipami.py [--fastq-dir data/fastq] [--recount]

Outputs in figure2_validation/results/:
    tables/exp<N>_<enzyme>_k<k>.csv   every k-mer of that length: counts, CLR difference, z-score, q, default selection
    selection_summary.csv             per experiment and length: k-mers selected, degenerate set, proven optimal, and the
                                      recovery of the published motif (recall) and the share of selected k-mers it covers
    provenance/01_run_tamipami.json   TAMIPAMI version and commit
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "downsampling"))
from provenance import record  # noqa: E402
import run_downsampling as ds  # noqa: E402  (reuses its cached full-depth counts and motif helpers)

OUT = HERE / "results"
# k-mer length shown for each enzyme: 3 for SpCas9, BrCas12b and Cas12i1, 4 for AsCas12a and LbCas12a (TTTV) and 5 for AmaTnpB (TTCAC, as in experiments.csv).
# Every experiment is also run at the length of its motif in experiments.csv.
SHOWN_K = {"AmaTnpB": 5, "AsCas12a": 4, "LbCas12a": 4}

DEFAULT_K = 3


def truncated_motif(motif, k, orientation):
    """The published motif as it reads at length k: shorter lengths drop the base farthest from the spacer
    (the rightmost base of a 3-prime motif, the leftmost base of a 5-prime motif)."""
    if len(motif) < k:  # a longer k-mer than the published motif: the extra base(s) farthest from the spacer are unconstrained
        pad = "N" * (k - len(motif))
        return motif + pad if orientation == "3prime" else pad + motif
    if len(motif) == k:
        return motif
    return motif[:k] if orientation == "3prime" else motif[-k:]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", type=Path, default=REPO / "data/fastq")
    ap.add_argument("--recount", action="store_true", help="ignore the cached counts and recount from the FASTQs")
    args = ap.parse_args()
    from tamipami import degenerate
    from tamipami.pam import pamSeqExp

    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    shared = REPO / "downsampling/results/counts_5mer.json"
    own = OUT / "counts_5mer.json"
    cache = own if (args.recount or not shared.exists()) else shared
    if args.recount and own.exists():
        own.unlink()
    counts = ds.full_counts(args.fastq_dir, cache)

    rows = []
    for key, e in counts.items():
        enzyme = ds.DISPLAY_NAMES.get(e["enzyme"], e["enzyme"])
        name = f"exp{key}_{enzyme}"
        motif, orient = e["motif"], e["orientation"]
        obj = pamSeqExp(ctl=e["control"], exp=e["experiment"], position=orient)
        for k in sorted({SHOWN_K.get(enzyme, DEFAULT_K), len(motif)}):
            df = obj.multikmerdict[k].copy()
            mask = obj.selected_mask(k)
            df["selected_default"] = mask
            shown = truncated_motif(motif, k, orient)
            truth = ds.motif_kmers(shown)
            df["published_motif"] = df["kmers"].isin(truth)
            df.to_csv(OUT / "tables" / f"{name}_k{k}.csv", index=False)
            sel = df.loc[mask, "kmers"].tolist()
            res = degenerate.solve_degenerates(sel) if sel else None
            hit = len(set(sel) & truth)
            rows.append(dict(
                experiment=key, enzyme=enzyme, orientation=orient, library=e["library"], k=k,
                shown_in_figure=k == SHOWN_K.get(enzyme, DEFAULT_K), published_motif=motif, motif_at_k=shown,
                n_motif_kmers=len(truth), n_selected=len(sel), n_kmers=len(df),
                motif_recall=hit / len(truth), motif_share_of_selected=hit / len(sel) if sel else float("nan"),
                degenerate_set=" ".join(res.codes) if res else "", n_degenerate=len(res.codes) if res else 0,
                proven_optimal=bool(res.proven_optimal) if res else True,
                control_reads=sum(e["control"].values()), experimental_reads=sum(e["experiment"].values())))
            print(f"{name} k={k}: {len(sel)} of {len(df)} selected, motif {shown} recall {hit}/{len(truth)}, "
                  f"degenerate {rows[-1]['degenerate_set'] or '-'}", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "selection_summary.csv", index=False)
    record(OUT, __file__)


if __name__ == "__main__":
    main()
