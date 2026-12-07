#!/usr/bin/env python
"""
Step 3. Does TAMIPAMI's own selection agree with the PAMs HT-PAMDA calls cleaved?

For each enzyme and TAMIPAMI timepoint: ROC-AUC / PR-AUC of the TAMIPAMI z-score against HT-PAMDA's cleaved set
(PAMs called cleaved in both spacers), and precision / recall / Jaccard of TAMIPAMI's default selection
(automatic cutoff, at most 50% of k-mers). 95% bootstrap CIs over PAMs. See README.md for the definitions.

Reference HT-PAMDA rates:
  original  - output of the UNMODIFIED HT-PAMDA code (`master`).  PRIMARY.
  corrected - output of the `proposed-fixes` branch (top-N normalization applied). SENSITIVITY.

Usage: PYTHONPATH=/path/to/tamipami python 03_set_recovery.py
Writes results/set_recovery.csv.
"""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from kt_lib import *
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from provenance import record  # noqa: E402

OUT = HERE / "results"
rng = np.random.default_rng(SEED)
counts = load_counts()

print("running TAMIPAMI ...")
TP = {(e, s): tamipami(counts, e, s) for e in ENZYMES for s in SECONDS}
Z = {k: tamipami_table(v)["zscore"] for k, v in TP.items()}


def set_recovery(reference):
    rows = []
    floor = ht_floor(RATES[reference])
    for e in ENZYMES:
        hts = ht_scores(RATES[reference], ENZYMES[e][0])
        cut = cut_set(hts, reference, floor)
        for s in SECONDS:
            z = Z[(e, s)].reindex(hts.index)
            y = cut.values.astype(int)
            idx = boot_indices(len(y), rng)

            def auc(i, z=z, y=y):
                return roc_auc_score(y[i], z.values[i]) if 0 < y[i].sum() < len(i) else np.nan

            def ap(i, z=z, y=y):
                return average_precision_score(y[i], z.values[i]) if y[i].sum() > 0 else np.nan

            sel, cutoff = tamipami_selected(TP[(e, s)])
            pred = hts.index.isin(sel)
            tp = int((pred & cut.values).sum())
            prec = tp / max(pred.sum(), 1)
            rec = tp / max(cut.sum(), 1)
            rows.append({
                "reference": reference, "enzyme": e, "timepoint_s": s,
                "n_cut_htpamda": int(cut.sum()), "prevalence": float(cut.mean()),
                "roc_auc": roc_auc_score(y, z), "roc_auc_lo": boot_ci(auc, idx)[0], "roc_auc_hi": boot_ci(auc, idx)[1],
                "pr_auc": average_precision_score(y, z), "pr_auc_lo": boot_ci(ap, idx)[0], "pr_auc_hi": boot_ci(ap, idx)[1],
                "tamipami_cutoff": cutoff, "n_selected": int(pred.sum()),
                "precision": prec, "recall": rec,
                "f1": 2 * prec * rec / (prec + rec) if prec + rec else 0.0,
                "jaccard": tp / max(int(pred.sum() + cut.sum() - tp), 1),
            })
    return pd.DataFrame(rows)


pd.concat([set_recovery(ref) for ref in RATES]).to_csv(OUT / "set_recovery.csv", index=False)
print("wrote", OUT / "set_recovery.csv")
record(Path(__file__).resolve().parent / "results", __file__)
