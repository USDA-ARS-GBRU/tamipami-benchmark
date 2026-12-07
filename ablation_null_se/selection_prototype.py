#!/usr/bin/env python
"""
Prototype: one test and one effect-size knob on top of the paper's compositional (CLR) model.

The published model is unchanged: CLR, paired Dirichlet sampler, empirical null (mu_left, sigma_left), z = (diff - mu) / sqrt(sigma^2 + SE^2), BH.
This script only changes how a SELECTION is made from the null-SE table (the 'null_se' variant of ablation_null_se.py, which has no binomial
check, no pseudo-count and no automatic cutoff), and compares the candidates on the same data as the ablation:

  z_only                 BH on z (delta = 0)                                          [what the null-SE change alone gives]
  z+binom(global)        BH on max(p_z, exact binomial p), reference share = global    [what pam.py does now]
  z+binom(uncut)         the same, reference share from the k-mers that are not depleted
  delta=D                BH on a threshold test: H0 "depletion <= D" i.e. z_D = (diff - mu - (-ln(1-D))) / sqrt(sigma^2 + SE^2)
  min_ctl=M              only k-mers with at least M control reads are tested (and counted in BH)
  min_exp=M              only k-mers whose expected experimental count under the null is at least M are tested: a detection limit
  combinations of the above

delta is the single, interpretable knob: depletion is 1 - exp(-(diff - mu)), the same quantity as true_percent_depleted.

Data: Zhang TnpB counts, HT-PAMDA example counts, and (optionally) exported k-mer tables from the web app (--exports).
Usage (tamipamienv, from ablation_null_se/):
    python selection_prototype.py [--exports lb3.csv lb4.csv] [--jobs 3]
Outputs in results_prototype/: zhang.csv, htpamda.csv, exports.csv, report.txt
"""
import argparse
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ablation_null_se as A  # noqa: E402

Q = 0.05
NEEDED = ["kmers", "ctl_raw", "exp_raw", "diff", "mu_left", "sigma_left", "diff_se", "zscore"]


# ----------------------------------------------------------------------------- selection rules
def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def z_delta(t, d):
    """z of the test 'depletion <= d' on the CLR scale (d = 0: the usual null-SE z)."""
    shift = -np.log(1.0 - d) if d > 0 else 0.0
    var = t["sigma_left"].to_numpy(float) ** 2 + t["diff_se"].to_numpy(float) ** 2
    return (t["diff"].to_numpy(float) - t["mu_left"].to_numpy(float) - shift) / np.sqrt(var)


def pi0_global(t):
    return float(t.exp_raw.sum() / (t.ctl_raw.sum() + t.exp_raw.sum()))


def pi0_uncut(t, z_max=2.0):
    """Experimental read share among the k-mers that are not depleted (z < z_max), iterated once."""
    keep = t["zscore"].to_numpy(float) < z_max
    if keep.sum() < 8:
        return pi0_global(t)
    return float(t.exp_raw[keep].sum() / (t.ctl_raw[keep].sum() + t.exp_raw[keep].sum()))


def select(t, d=0.0, binom=None, min_ctl=0, min_exp=0):
    """Boolean mask of selected k-mers (q <= 0.05 among the tested k-mers, z_d > 0).

    min_ctl: test only k-mers with at least this many control reads.
    min_exp: test only k-mers whose expected experimental count under the null (control reads x the library ratio of the
             uncut k-mers) is at least this: below it a depletion cannot be told from counting noise."""
    ok = (t["ctl_raw"].to_numpy() >= min_ctl)
    if min_exp:
        pi = pi0_uncut(t)
        c = t["ctl_raw"].to_numpy()
        ok = ok & (np.minimum(c, c * pi / (1.0 - pi)) >= min_exp)  # smaller library, as in pam._limiting_counts
    z = z_delta(t, d)
    p = st.norm.sf(z)
    if binom is not None:
        pi = pi0_global(t) if binom == "global" else pi0_uncut(t)
        n = (t["ctl_raw"] + t["exp_raw"]).to_numpy()
        pc = np.where(n > 0, st.binom.cdf(t["exp_raw"].to_numpy(), n, pi), 1.0)
        p = np.maximum(p, pc)
    q = np.ones(len(t))
    if ok.any():
        q[ok] = bh(p[ok])
    return ok & (q <= Q) & (z > 0)


RULES = {
    "z_only": dict(),
    "z+binom(global)": dict(binom="global"),
    "z+binom(uncut)": dict(binom="uncut"),
    "delta=0.25": dict(d=0.25),
    "delta=0.50": dict(d=0.50),
    "delta=0.75": dict(d=0.75),
    "delta=0.10": dict(d=0.10),
    "min_ctl=100": dict(min_ctl=100),
    "min_exp=50": dict(min_exp=50),
    "min_exp=100": dict(min_exp=100),
    "min_exp=50,delta=0.10": dict(min_exp=50, d=0.10),
    "min_exp=50,delta=0.25": dict(min_exp=50, d=0.25),
    "min_exp=100,delta=0.25": dict(min_exp=100, d=0.25),
    "min_exp=50,delta=0.50": dict(min_exp=50, d=0.50),
    "binom(uncut),delta=0.50": dict(binom="uncut", d=0.50),
}


# ----------------------------------------------------------------------------- build null-SE tables
def tables_zhang(mod, counts_dir):
    import json

    runs = pd.read_csv(A.ZHANG / "runs.tsv", sep="\t", dtype={"run": str})
    truth = pd.read_csv(A.ZHANG / "truth_tams.tsv", sep="\t")
    runs["enzyme"] = runs["enzyme"].str.replace("^TAM_", "", regex=True)
    tmap = dict(zip(truth.enzyme, truth.truth_tam))
    cnt = lambda r: json.loads((Path(counts_dir) / f"{r}.json").read_text())["counts"]  # noqa: E731
    ctl = cnt(A.CONTROL_RUN)
    out = []
    for r in runs[runs.group != "control"].itertuples():
        if not (Path(counts_dir) / f"{r.run}.json").exists():
            continue
        tam = tmap.get(r.enzyme)
        obj = mod.pamSeqExp(ctl=ctl, exp=cnt(r.run), position=A.ZHANG_ORIENTATION)
        for k in A.ZHANG_KS:
            t = obj.multikmerdict[k][NEEDED].copy()
            out.append(dict(run=r.run, enzyme=r.enzyme, group=r.group, k=k, tam=tam if isinstance(tam, str) else "", table=t))
    return out


def eval_zhang(entries):
    rows = []
    for name, kw in RULES.items():
        for e in entries:
            t = e["table"]
            m = select(t, **kw)
            truth = (t.kmers.str.endswith(e["tam"]).to_numpy() if e["tam"] and len(e["tam"]) <= e["k"] else np.zeros(len(t), bool))
            rows.append(dict(rule=name, run=e["run"], enzyme=e["enzyme"], group=e["group"], k=e["k"], primary=(e["tam"] != "" and len(e["tam"]) == e["k"]),
                             n_sel=int(m.sum()), truth_called=bool(m[truth].any()) if truth.any() else np.nan,
                             reads_per_kmer=float(t.exp_raw.sum() / len(t))))
    return pd.DataFrame(rows)


def summarize_zhang(df):
    out = {}
    for name in RULES:
        d = df[df.rule == name]
        a = d[(d.group == "active_28") & d.primary]
        row = {"truth_called (of %d)" % len(a): int(a.truth_called.sum()), "calls_in_active_median": float(a.n_sel.median())}
        for k in A.ZHANG_KS:
            n = d[(d.group == "no_signal_36") & (d.k == k)]
            dd = n[n.reads_per_kmer >= A.MIN_DEPTH]
            row[f"null_runs_called_k{k} (of {len(n)})"] = int((n.n_sel > 0).sum())
            row[f"null_calls_k{k}"] = int(n.n_sel.sum())
            row[f"null_runs_called_k{k}_depth>=100 (of {len(dd)})"] = int((dd.n_sel > 0).sum())
        out[name] = row
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------- HT-PAMDA
def eval_htpamda(mod, htp):
    sys.path.insert(0, str(htp))
    import kt_lib as K

    counts = K.load_counts()
    floor = K.ht_floor(K.RATES["original"])
    comps, nulls = [], []
    for e, (sample, _) in K.ENZYMES.items():
        hts = K.ht_scores(K.RATES["original"], sample)
        cleaved = K.cut_set(hts, "original", floor).to_numpy()
        strong = K.strong_set(hts, 480).to_numpy()
        for s in K.SECONDS:
            ctl = K.pooled_counts(counts, "control", K.LANES)
            exp = K.pooled_counts(counts, K.sample_key(e, s), K.LANES)
            obj = mod.pamSeqExp(ctl=ctl, exp=exp, position=K.ORIENTATION)
            t = obj.multikmerdict[K.PAMLEN][NEEDED].set_index("kmers", drop=False).reindex(hts.index)
            comps.append(dict(enzyme=e, s=s, table=t.reset_index(drop=True), cleaved=cleaved, strong=strong))
    for a_l, b_l, tag in ((K.HALVES["A"], K.HALVES["B"], "A_vs_B"), (K.HALVES["B"], K.HALVES["A"], "B_vs_A")):
        obj = mod.pamSeqExp(ctl=K.pooled_counts(counts, "control", a_l), exp=K.pooled_counts(counts, "control", b_l), position=K.ORIENTATION)
        nulls.append(dict(tag=tag, table=obj.multikmerdict[K.PAMLEN][NEEDED].copy()))
    rows = []
    for name, kw in RULES.items():
        P = R = Rs = N = FP = 0
        for c in comps:
            m = select(c["table"], **kw)
            tp = int((m & c["cleaved"]).sum())
            N += int(m.sum()); P += tp; FP += int((m & ~c["cleaved"]).sum())
            R += tp / max(int(c["cleaved"].sum()), 1)
            Rs += int((m & c["strong"]).sum()) / max(int(c["strong"].sum()), 1)
        nn = sum(int(select(n["table"], **kw).sum()) for n in nulls)
        rows.append(dict(rule=name, selected_total=N, not_cleaved=FP, precision=P / max(N, 1), recall_cleaved_mean=R / len(comps),
                         recall_strong480_mean=Rs / len(comps), control_vs_control_calls=nn))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- exported tables from the web app
def eval_exports(paths):
    rows = []
    for p in paths:
        t = pd.read_csv(p)
        k = len(t.kmers.iloc[0])
        for name, kw in RULES.items():
            m = select(t, **kw)
            dep = 1 - np.exp(-(t["diff"] - t["mu_left"]))
            rows.append(dict(file=Path(p).name, k=k, rule=name, n_sel=int(m.sum()), n_sel_below_50pct_depleted=int((m & (dep < 0.5)).sum()),
                             selected=" ".join(t.kmers[m].tolist()) if m.sum() <= 40 else f"{int(m.sum())} k-mers"))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zhang-counts", default=str(A.ZHANG / "results" / "counts"))
    ap.add_argument("--htpamda-dir", default=str(A.HTP_DEFAULT))
    ap.add_argument("--orig-pam", help="unused; kept for symmetry with ablation_null_se.py")
    ap.add_argument("--current-pam", default=str(A.REPO / "tamipami" / "pam.py"))
    ap.add_argument("--exports", nargs="*", default=[], help="k-mer tables exported from the web app (csv)")
    ap.add_argument("--out", default=str(HERE / "results_prototype"))
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    src = A.variant_source("null_se", None, Path(args.current_pam).read_text())
    with tempfile.TemporaryDirectory() as tmp:
        mod = A.load_variant("null_se", src, tmp)
        print("Zhang: building null-SE tables ...", flush=True)
        entries = tables_zhang(mod, args.zhang_counts)
        zdf = eval_zhang(entries)
        zdf.to_csv(out / "zhang.csv", index=False)
        zs = summarize_zhang(zdf)
        lines = ["SELECTION PROTOTYPE (CLR model unchanged; q <= 0.05)", "", "Zhang TnpB screen", zs.round(2).to_string(), ""]
        htp = Path(args.htpamda_dir)
        if (htp / "kt_lib.py").exists() and (htp / "results" / "counts" / "counts_by_lane.json").exists():
            print("HT-PAMDA ...", flush=True)
            h = eval_htpamda(mod, htp)
            h.to_csv(out / "htpamda.csv", index=False)
            lines += ["HT-PAMDA example data (9 comparisons, original rates, cleaved set; strong = half-life <= 480 s)", h.round(3).to_string(index=False), ""]
    if args.exports:
        e = eval_exports(args.exports)
        e.to_csv(out / "exports.csv", index=False)
        lines += ["Web-app exports"]
        for f, g in e.groupby("file"):
            lines += [f"  {f} (k={g.k.iloc[0]})", g[["rule", "n_sel", "n_sel_below_50pct_depleted", "selected"]].to_string(index=False), ""]
    (out / "report.txt").write_text("\n".join(lines) + "\n")
    A.record(out, __file__)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
