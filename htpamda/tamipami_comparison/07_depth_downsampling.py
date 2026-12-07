#!/usr/bin/env python
"""
Step 7. Detection limit: how much sequencing depth does TAMIPAMI need? (Reviewer 1, comment 6)

Thins the cached 4-mer counts (control and experiment together) to a series of depths, reruns TAMIPAMI's default
selection at each depth, and scores it against the HT-PAMDA strong set (half-life <= STRONG_T s in both spacers,
original rates, the same reference as step 4). Thinning is binomial (each read kept with probability f), seeded.

Depth is reported in experimental reads per PAM (reads x f / 256) so it can be compared with other libraries, e.g. AmaTnpB
(130,279 experimental reads over 1,024 5-mers = about 127 reads per k-mer).

Usage: PYTHONPATH=/path/to/tamipami python 07_depth_downsampling.py [--reps 10] [--strong 480]
Writes results/depth_downsampling.csv (one row per run) and results/depth_downsampling_summary.csv.
Only the TAMIPAMI side is thinned here; HT-PAMDA is not rerun at reduced depth.
"""
import argparse
import numpy as np
import pandas as pd

from kt_lib import *
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from provenance import record  # noqa: E402

FRACTIONS = [1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125]

ap = argparse.ArgumentParser()
ap.add_argument("--reps", type=int, default=10)
ap.add_argument("--strong", type=int, default=480, help="strong set: HT-PAMDA half-life <= this many seconds")
args = ap.parse_args()

OUT = HERE / "results"
rng = np.random.default_rng(SEED + 11)
counts = load_counts()


def auc(y, z):
    """ROC-AUC by the rank-sum (Mann-Whitney) identity; ties get average ranks."""
    y = np.asarray(y, bool); z = pd.Series(np.asarray(z, float))
    if y.sum() == 0 or y.sum() == len(y):
        return np.nan
    r = z.rank().values
    return float((r[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum()))


def thin(d, f):
    return {k: int(rng.binomial(n, f)) for k, n in d.items()}


rows = []
for e in ENZYMES:
    h = ht_scores(RATES["original"], ENZYMES[e][0])
    strong = strong_set(h, args.strong)
    cleaved = cut_set(h, "original", ht_floor(RATES["original"]))
    for s in SECONDS:
        ctl0 = pooled_counts(counts, "control", LANES)
        exp0 = pooled_counts(counts, sample_key(e, s), LANES)
        n_exp = sum(exp0.values())
        for f in FRACTIONS:
            for rep in range(args.reps if f < 1 else 1):  # full depth is deterministic
                ctl, exp = (ctl0, exp0) if f == 1 else (thin(ctl0, f), thin(exp0, f))
                rec = {"enzyme": e, "timepoint_s": s, "fraction": f, "rep": rep,
                       "exp_reads": int(sum(exp.values())), "reads_per_pam": sum(exp.values()) / 4 ** PAMLEN}
                try:
                    from tamipami.pam import pamSeqExp
                    obj = pamSeqExp(ctl=ctl, exp=exp, position=ORIENTATION)
                    z = tamipami_table(obj)["zscore"].reindex(h.index)
                    sel, cutoff = tamipami_selected(obj)
                    pred = h.index.isin(sel)
                    ys, yc = strong.values, cleaved.values
                    rec.update({
                        "n_selected": int(pred.sum()), "cutoff": cutoff,
                        "strong_n": int(ys.sum()), "strong_recall": float(pred[ys].mean()) if ys.sum() else np.nan,
                        "strong_precision": float(ys[pred].mean()) if pred.sum() else np.nan,
                        "strong_auc": auc(ys, z.values),
                        "cleaved_precision": float(yc[pred].mean()) if pred.sum() else np.nan,
                        "cleaved_auc": auc(yc, z.values)})
                except Exception as ex:  # keep going; record the failure
                    rec["error"] = repr(ex)[:200]
                rows.append(rec)
    print(e, "done", flush=True)

df = pd.DataFrame(rows)
df.to_csv(OUT / "depth_downsampling.csv", index=False)
num = [c for c in ["n_selected", "strong_recall", "strong_precision", "strong_auc", "cleaved_precision", "cleaved_auc"] if c in df]
g = df.groupby(["enzyme", "timepoint_s", "fraction"])
summ = g[num].agg(["mean", lambda x: x.quantile(0.025), lambda x: x.quantile(0.975)])
summ.columns = [f"{a}_{'mean' if b == 'mean' else ('lo' if 'lambda' in str(b) and b == summ.columns[0][1] else b)}" for a, b in summ.columns]
summ = g[num].mean().add_suffix("_mean").join(g[num].quantile(0.025).add_suffix("_lo")).join(g[num].quantile(0.975).add_suffix("_hi"))
summ["reads_per_pam"] = g["reads_per_pam"].mean()
summ.reset_index().to_csv(OUT / "depth_downsampling_summary.csv", index=False)
print(summ.round(2).to_string())
record(Path(__file__).resolve().parent / "results", __file__)
