#!/usr/bin/env python
"""
Step 4. Identification of STRONGLY cleaved PAMs (the ones that matter for genome editing).

A. Half-life sweep. "Strong" = HT-PAMDA half-life <= T in both spacers, T in HALF_LIVES (= the three timepoints, fixed
   in advance). For every enzyme, TAMIPAMI timepoint and T: ROC-AUC of the TAMIPAMI z-score, and recall / precision of
   TAMIPAMI's own default selection, with 95% bootstrap CIs over PAMs. Also a continuous curve over the rate threshold.
B. Cross-split: TAMIPAMI on one lane half against the strong set defined by unmodified HT-PAMDA on the other half,
   with HT-PAMDA's own half-vs-half agreement on the same set as the ceiling.
C. Canonical PAM check (SpCas9 only): the one reference that does not come from HT-PAMDA. NGG is the known SpCas9 PAM.
   Both methods are scored against it. For SpG and SpRY no PAM definition independent of HT-PAMDA is used.

Usage: PYTHONPATH=/path/to/tamipami python 04_strong_cleavage.py
"""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from kt_lib import *
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from provenance import record  # noqa: E402

OUT = HERE / "results"
rng = np.random.default_rng(SEED + 7)
counts = load_counts()
enz_ts = [(e, s) for e in ENZYMES for s in SECONDS]
print("running TAMIPAMI ...")
TP = {(e, s, d): tamipami(counts, e, s, **kw) for e, s in enz_ts for d, kw in
      [("all", {}), ("A", {"lanes": HALVES["A"]}), ("B", {"lanes": HALVES["B"]})]}
SEL = {k: tamipami_selected(v)[0] for k, v in TP.items()}
Z = {k: tamipami_table(v)["zscore"] for k, v in TP.items()}


def metrics(y, z, pred, n_boot_idx):
    """AUC, recall, precision, Jaccard with bootstrap CIs. y, pred boolean arrays; z scores."""
    def rec(i): return pred[i][y[i]].mean() if y[i].sum() else np.nan
    def prec(i): return y[i][pred[i]].mean() if pred[i].sum() else np.nan
    def auc(i): return roc_auc_score(y[i], z[i]) if 0 < y[i].sum() < len(i) else np.nan
    tp = int((y & pred).sum())
    out = {"n_strong": int(y.sum()), "n_selected": int(pred.sum()), "tp": tp, "missed": int(y.sum()) - tp,
           "recall": tp / max(y.sum(), 1), "precision": tp / max(pred.sum(), 1),
           "jaccard": tp / max(int((y | pred).sum()), 1),
           "roc_auc": roc_auc_score(y, z) if 0 < y.sum() < len(y) else np.nan}
    for name, f in [("recall", rec), ("precision", prec), ("roc_auc", auc)]:
        lo, hi = boot_ci(f, n_boot_idx)
        out[f"{name}_lo"], out[f"{name}_hi"] = lo, hi
    return out


# ---- A. half-life sweep ---------------------------------------------------------------------
rows = []
for ref in RATES:
    for e in ENZYMES:
        h = ht_scores(RATES[ref], ENZYMES[e][0])
        idx = boot_indices(len(h), rng)
        for T in HALF_LIVES:
            y = strong_set(h, T).values
            for s in SECONDS:
                z = Z[(e, s, "all")].reindex(h.index).values
                pred = h.index.isin(SEL[(e, s, "all")])
                r = {"reference": ref, "enzyme": e, "timepoint_s": s, "half_life_le_s": T}
                if y.sum() == 0:
                    r["n_strong"] = 0
                else:
                    r.update(metrics(y, z, pred, idx))
                    r["missed_pams"] = ",".join(h.index[y & ~pred])
                rows.append(r)
sweep = pd.DataFrame(rows)
sweep.to_csv(OUT / "strong_cleavage_halflife.csv", index=False)

# continuous curve (original rates): recall and precision vs rate threshold
curve = []
for e in ENZYMES:
    h = ht_scores(RATES["original"], ENZYMES[e][0])
    for thr in np.arange(-4.0, -1.74, 0.125):
        y = ((h.SPACER1 > thr) & (h.SPACER2 > thr)).values
        if y.sum() == 0:
            continue
        for s in SECONDS:
            pred = h.index.isin(SEL[(e, s, "all")])
            tp = (y & pred).sum()
            curve.append({"enzyme": e, "timepoint_s": s, "log10k_threshold": thr, "n_strong": int(y.sum()),
                          "recall": tp / y.sum(), "precision": tp / max(pred.sum(), 1)})
pd.DataFrame(curve).to_csv(OUT / "strong_cleavage_curve.csv", index=False)

# ---- B. cross-split ---------------------------------------------------------------------------
half = {h: HERE / f"results/htpamda_lane_halves/rates_lanes_{h}.csv" for h in HALVES}
rows = []
for e in ENZYMES:
    hh = {k: ht_scores(f, ENZYMES[e][0]) for k, f in half.items()}
    for T in HALF_LIVES:
        ya, yb = strong_set(hh["A"], T), strong_set(hh["B"], T)
        ceiling = float((ya & yb).sum() / max((ya | yb).sum(), 1))
        if ya.sum() == 0 or yb.sum() == 0:
            continue
        for s in SECONDS:
            res = []
            for tp_half, ht_half, y in [("A", "B", yb), ("B", "A", ya)]:
                idx = y.index
                pred = idx.isin(SEL[(e, s, tp_half)])
                yv = y.values
                tp = (yv & pred).sum()
                res.append((roc_auc_score(yv, Z[(e, s, tp_half)].reindex(idx).values), tp / yv.sum(), tp / max(pred.sum(), 1),
                            int(yv.sum())))
            a = np.mean(res, axis=0)
            rows.append({"enzyme": e, "timepoint_s": s, "half_life_le_s": T, "n_strong_mean": a[3],
                         "roc_auc": a[0], "recall": a[1], "precision": a[2],
                         "htpamda_AvsB_strong_set_jaccard": ceiling})
pd.DataFrame(rows).to_csv(OUT / "strong_cleavage_cross_split.csv", index=False)

# ---- C. canonical PAM check, SpCas9 -------------------------------------------------------------
rows = []
h0 = ht_scores(RATES["original"], "sample_01")
truth = np.array([is_ngg(p) for p in h0.index])
idx = boot_indices(len(h0), rng)
for s in SECONDS:
    z = Z[("SpCas9", s, "all")].reindex(h0.index).values
    pred = h0.index.isin(SEL[("SpCas9", s, "all")])
    rows.append({"method": "TAMIPAMI default selection", "timepoint_s": s, **metrics(truth, z, pred, idx)})
for ref in RATES:
    h = ht_scores(RATES[ref], "sample_01")
    for T in HALF_LIVES:
        pred = strong_set(h, T).reindex(h0.index).values
        r = metrics(truth, h["mean"].reindex(h0.index).values, pred, idx)
        rows.append({"method": f"HT-PAMDA ({ref}) half-life <= {T}s", "timepoint_s": np.nan, **r})
pd.DataFrame(rows).to_csv(OUT / "canonical_pam_spcas9.csv", index=False)
print(pd.DataFrame(rows)[["method", "timepoint_s", "n_selected", "recall", "precision", "roc_auc", "roc_auc_lo"]].round(2).to_string(index=False))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
c = pd.read_csv(OUT / "strong_cleavage_curve.csv")
COL = {60: "#4c78a8", 480: "#f58518", 1920: "#54a24b"}
fig, ax = plt.subplots(2, 3, figsize=(12, 6.5), sharex=True, sharey=True)
for j, e in enumerate(ENZYMES):
    for s in SECONDS:
        g = c[(c.enzyme == e) & (c.timepoint_s == s)]
        ax[0, j].plot(g.log10k_threshold, g.recall, color=COL[s], label=f"{s} s")
        ax[1, j].plot(g.log10k_threshold, g.precision, color=COL[s])
    for T, ls in zip(HALF_LIVES, ["-", "--", ":"]):
        for r in (0, 1):
            ax[r, j].axvline(np.log10(np.log(2) / T), color="grey", ls=ls, lw=0.8)
    ax[0, j].set_title(e); ax[1, j].set_xlabel("HT-PAMDA log10 k threshold for 'strong'")
ax[0, 0].set_ylabel("recall of strong PAMs"); ax[1, 0].set_ylabel("precision of selection")
ax[0, 0].legend(title="TAMIPAMI timepoint", fontsize=8)
fig.suptitle("TAMIPAMI default selection vs. strong HT-PAMDA PAMs (original rates; grey: half-life 1920, 480, 60 s)", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "strong_cleavage_curve.png", dpi=150)
print("done")
record(Path(__file__).resolve().parent / "results", __file__)
