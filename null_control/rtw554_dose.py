#!/usr/bin/env python
"""
How much of the NGG (SpCas9 PAM) signal is already gone from RTW554 control 2?

For k = 3, 4, 5 and each SpCas9 experiment:
  * rank k-mers by TAMIPAMI's depletion (`diff`) for control 2 vs. control 1 and experiment vs. control 1;
  * regress ln(control 2 / control 1) on ln(experiment / control 1) over all k-mers (log-log slope);
  * regress the same ratios on the linear scale. If control 2 = (1 - f) uncut + f experiment-like material,
    r_ctl2 = (1 - f) + f * r_exp, so the linear slope is f. The log-log slope is not a fraction.
  * 1 - (NGG share ratio), the fraction of NGG molecules missing, which needs no experiment.
Ratios are taken relative to the non-NGG total, so uncut k-mers sit at 1. Intervals: OLS 95% CI over k-mers, and a
percentile bootstrap that resamples reads (multinomial, seeded) in all three libraries (counting noise only).

Usage: python null_control/rtw554_dose.py   (bbmerge.sh on PATH)
Outputs: results/rtw554_dose_*.csv, results/rtw554_dose_SUMMARY.md, results/provenance/rtw554_dose.json
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from tamipami.config import config
from tamipami.fastq import process
from tamipami.pam import pamSeqExp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from provenance import record  # noqa: E402

OUT = Path(__file__).resolve().parent / "results"
SEED, BOOT = 20261207, 5000
LIBS = {"ctl1": "LibraryRTW554_{}_001", "ctl2": "LibraryRTW554_{}_002",
        "exp1": "SpyCas9_{}_001", "exp2": "SpyCas9_{}_002"}
NAMES = ["".join(p) for p in itertools.product("ACGT", repeat=5)]


def count():
    sp = config["spacer_dict"]["RTW554"]
    out = {}
    for name, pat in LIBS.items():
        r1, r2 = (str(REPO / "data/fastq" / (pat.format(r) + ".fastq.gz")) for r in ("R1", "R2"))
        out[name] = process(r1, r2, 5, sp["spacer"], sp["orientation"])[0]
        print(f"counted {name}: {sum(out[name].values()):,} reads with a 5-mer", flush=True)
    return out


def ratios(x, x1, ngg):
    """Abundance ratio to control 1, scaled so the non-NGG total is unchanged. Last axis is k-mers."""
    a, b = x + 0.5, x1 + 0.5
    return (a / b) * (b[..., ~ngg].sum(-1, keepdims=True) / a[..., ~ngg].sum(-1, keepdims=True))


def slope(x, y):
    x, y = x - x.mean(-1, keepdims=True), y - y.mean(-1, keepdims=True)
    return (x * y).sum(-1) / (x * x).sum(-1)


def main():
    counts = count()
    vec = {n: np.array([c.get(m, 0) for m in NAMES]) for n, c in counts.items()}
    rng = np.random.default_rng(SEED)
    boot5 = {n: rng.multinomial(v.sum(), v / v.sum(), size=BOOT) for n, v in vec.items()}

    ranks, fits, top, ngg_rows = [], [], [], []
    objs = {n: pamSeqExp(ctl=counts["ctl1"], exp=counts[n], position="3prime") for n in ("ctl2", "exp1", "exp2")}
    for k in (3, 4, 5):
        step = 4 ** (5 - k)  # 3prime: a k-mer is the first k bases, so its 5-mers are contiguous
        kmers = np.array(NAMES[::step]).astype(f"U{k}")
        ngg = np.array([m[1:3] == "GG" for m in kmers])
        agg = lambda a: a.reshape(*a.shape[:-1], -1, step).sum(-1)
        x = {n: agg(v) for n, v in vec.items()}
        xb = {n: agg(v) for n, v in boot5.items()}

        for n, obj in objs.items():
            t = obj.multikmerdict[k].sort_values("diff", ascending=False).reset_index(drop=True)
            t.insert(0, "depletion_rank", t.index + 1)
            t.insert(0, "k", k)
            t.insert(0, "comparison", f"{n} vs ctl1")
            ranks.append(t[["comparison", "k", "depletion_rank", "kmers", "ctl_raw", "exp_raw", "diff", "zscore",
                            "p_adjust_BH"]])
            is_ngg = t.kmers.str[1:3] == "GG"
            first_other, best_other = t[~is_ngg].iloc[0], t[~is_ngg].nlargest(1, "zscore").iloc[0]
            m = int(ngg.sum())
            top.append({"comparison": f"{n} vs ctl1", "k": k, "n_ngg": m, "ngg_in_top_n": int(is_ngg[:m].sum()),
                        "min_ngg_z": t[is_ngg].zscore.min(), "next_kmer": first_other.kmers,
                        "next_rank": int(first_other.depletion_rank), "next_z": first_other.zscore,
                        "max_other_z_kmer": best_other.kmers, "max_other_z": best_other.zscore})

        r2, r2b = ratios(x["ctl2"], x["ctl1"], ngg), ratios(xb["ctl2"], xb["ctl1"], ngg)
        # Fraction of NGG molecules missing from control 2 (pooled over the NGG k-mers)
        pooled = lambda a, b: (a[..., ngg].sum(-1) / b[..., ngg].sum(-1)) / (a[..., ~ngg].sum(-1) / b[..., ~ngg].sum(-1))
        missing, mb = 1 - pooled(x["ctl2"], x["ctl1"]), 1 - pooled(xb["ctl2"], xb["ctl1"])
        for e in ("exp1", "exp2"):
            re, reb = ratios(x[e], x["ctl1"], ngg), ratios(xb[e], xb["ctl1"], ngg)
            for scale, X, Y, Xb, Yb in (("log-log", np.log(re), np.log(r2), np.log(reb), np.log(r2b)),
                                        ("linear", re, r2, reb, r2b)):
                f = stats.linregress(X, Y)
                half = stats.t.ppf(0.975, len(X) - 2) * f.stderr
                lo, hi = np.quantile(slope(Xb, Yb), [0.025, 0.975])
                fits.append({"k": k, "experiment": e, "scale": scale, "slope": f.slope, "ols_lo": f.slope - half,
                             "ols_hi": f.slope + half, "boot_lo": lo, "boot_hi": hi, "intercept": f.intercept,
                             "r2": f.rvalue ** 2, "slope_non_ngg_only": slope(X[~ngg], Y[~ngg]),
                             "slope_ngg_only": slope(X[ngg], Y[ngg])})
        s = r2[ngg]
        lo, hi = np.quantile(mb, [0.025, 0.975])
        # Spread of per-k-mer survival expected from counting noise alone, for comparison with the observed SD
        ngg_rows.append({"k": k, "n_ngg": int(ngg.sum()), "fraction_missing": missing, "boot_lo": lo, "boot_hi": hi,
                         "survival_median": np.median(s), "survival_min": s.min(), "survival_max": s.max(),
                         "survival_sd": s.std(ddof=1), "counting_sd": np.sqrt((r2b[:, ngg].var(0, ddof=1)).mean()),
                         "median_ctl2_reads": np.median(x["ctl2"][ngg])})

    ranks, fits, top, ngg_t = pd.concat(ranks), pd.DataFrame(fits), pd.DataFrame(top), pd.DataFrame(ngg_rows)
    OUT.mkdir(exist_ok=True)
    for name, df in (("ranks", ranks), ("fits", fits), ("top", top), ("ngg", ngg_t)):
        df.to_csv(OUT / f"rtw554_dose_{name}.csv", index=False)
    record(OUT, __file__)
    pd.set_option("display.width", 250)
    for df in (top, fits, ngg_t):
        print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
