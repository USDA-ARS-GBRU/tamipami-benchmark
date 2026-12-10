#!/usr/bin/env python
"""
Ablation of the Hauck-Donner fix in tamipami/pam.py, on data it was NOT tuned on as well as the Zhang TnpB data.

The fix is the standard error of the z test computed under the null. This script runs two versions of pam.py on the same inputs:

  original         pam.py from the last release commit (default 09a686b), i.e. before the fix
  null_se          pam.py of the tamipami checkout (v0.5.0): SE of the z test computed under the null (experimental draw
                   centered on the shared baseline). It also includes the fixed zero-count pseudo-count of v0.5.0. A binomial
                   check tried during development is not in the code; earlier four- and five-column results are in the git history.

Variants can be made from the working tree by exact string replacement (REVERT/REVERTS below; it stops with an error if the
text it expects is not found), so no flags are added to the shipped code. REVERT is empty now.

Inputs and what is measured (all use BH q <= 0.05 as the selection rule; the automatic cutoff is also reported for HT-PAMDA)
  Xiang TnpB (xiang_tnpb/results/counts, control TAM_NC; 5prime, k = 4 and 5)
      recall   truth TAM called (BH) at its primary k, out of 28 active systems
      null     no-signal systems (36) with any BH call, and the number of calls, all and restricted to >= 100 reads/k-mer
      other    de novo systems with a call; z of ISEfa4 TTTAA (the Hauck-Donner case)
  HT-PAMDA example data (SpCas9, SpG, SpRY; 3prime, 4-mers; htpamda/tamipami_comparison/results/counts)
      auc      ROC-AUC of z against HT-PAMDA's cleaved set and its half-life <= 480 s set (original rates)
      select   precision and recall of the BH selection and of the automatic-cutoff selection against the cleaved set
      null     control lanes (1,3) vs control lanes (2,4), both directions: same library, no cutting, so any call is false

Reading the results: a piece earns its place only if it helps on Zhang recall (ISEfa4) without costing null calls on either
dataset or HT-PAMDA precision/AUC. HT-PAMDA is the check that was not used to develop the change.

Usage (tamipami-benchmark environment, from the repo root, with ../tamipami checked out at v0.5.0):
    python ablation_null_se/ablation_null_se.py [--jobs 3] [--orig-ref 09a686b | --orig-pam path/to/old_pam.py]
Outputs in ablation_null_se/results/: zhang_runs.csv, zhang_summary.csv, htpamda_rows.csv, htpamda_summary.csv,
htpamda_null.csv, report.txt
"""
import argparse
import importlib.util
import json
import subprocess
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent  # this repository
# The tamipami checkout whose pam.py is benchmarked (git history gives the original). Set TAMIPAMI_REPO to override.
REPO = Path(os.environ.get("TAMIPAMI_REPO", BENCH.parent / "tamipami")).resolve()
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(BENCH))
from provenance import record  # noqa: E402

ZHANG = BENCH / "xiang_tnpb"
HTP_DEFAULT = BENCH / "htpamda" / "tamipami_comparison"
CONTROL_RUN = "SRR23592606"
ZHANG_ORIENTATION = "5prime"
ZHANG_KS = (4, 5)
MIN_DEPTH = 100  # reads per k-mer for the "adequate depth" null count
VARIANTS = ["original", "null_se"]

# pieces of the fix, as exact (current text -> reverted text) replacements in the working-tree pam.py
REVERT = {}
REVERTS = {"null_se": []}


# ----------------------------------------------------------------------------- building the variants
def variant_source(name, orig_source, current_source):
    if name == "original":
        return orig_source
    src = current_source
    for piece in REVERTS[name]:
        old, new = REVERT[piece]
        if src.count(old) != 1:
            raise SystemExit(f"cannot build variant {name!r}: expected exactly one copy of {old!r} in tamipami/pam.py, "
                             f"found {src.count(old)}. The code changed; update REVERT in this script.")
        src = src.replace(old, new)
    return src


def load_variant(name, source, tmpdir):
    """Import `source` as a submodule of the tamipami package (so its relative imports work)."""
    path = Path(tmpdir) / f"pam_{name.replace('+', '_')}.py"
    path.write_text(source)
    modname = f"tamipami._pam_{name.replace('+', '_')}"
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[modname] = mod
    spec.loader.exec_module(mod)
    return mod


# ----------------------------------------------------------------------------- helpers
def auc(score, y):
    """ROC-AUC (Mann-Whitney, ties averaged). nan if one class is empty."""
    score, y = np.asarray(score, float), np.asarray(y, bool)
    n1, n0 = int(y.sum()), int((~y).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = pd.Series(score).rank().to_numpy()
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def prec_rec(pred, truth):
    pred, truth = np.asarray(pred, bool), np.asarray(truth, bool)
    tp = int((pred & truth).sum())
    return (tp / pred.sum() if pred.sum() else float("nan")), (tp / truth.sum() if truth.sum() else float("nan"))


def auto_cutoff(mod, obj, k, frac):
    try:
        return float(obj.limit_cutoff(k, obj.find_breakpoint(k), frac))
    except Exception:
        return float("nan")


# ----------------------------------------------------------------------------- Zhang
def run_zhang(mod, counts_dir):
    runs = pd.read_csv(ZHANG / "runs.tsv", sep="\t", dtype={"run": str})
    truth = pd.read_csv(ZHANG / "truth_tams.tsv", sep="\t")
    runs["enzyme"] = runs["enzyme"].str.replace("^TAM_", "", regex=True)
    tmap = dict(zip(truth.enzyme, truth.truth_tam))

    def cnt(r):
        f = Path(counts_dir) / f"{r}.json"
        return json.loads(f.read_text())["counts"] if f.exists() else None

    ctl = cnt(CONTROL_RUN)
    rows = []
    for r in runs[runs.group != "control"].itertuples():
        exp = cnt(r.run)
        if exp is None:
            continue
        tam = tmap.get(r.enzyme)
        primary = len(tam) if isinstance(tam, str) else None
        obj = mod.pamSeqExp(ctl=ctl, exp=exp, position=ZHANG_ORIENTATION)
        for k in ZHANG_KS:
            t = obj.multikmerdict[k]
            z, bh = t["zscore"].to_numpy(float), t["is_statistically_cut"].to_numpy().astype(bool)
            names = t["kmers"].to_numpy()
            is_truth = np.array([isinstance(tam, str) and len(tam) <= k and m.endswith(tam) for m in names])
            rows.append(dict(run=r.run, enzyme=r.enzyme, group=r.group, k=k, primary=(k == primary), truth_tam=tam if isinstance(tam, str) else "",
                             reads_per_kmer=float(t["exp_raw"].sum()) / len(t), n_bh=int(bh.sum()), max_z=float(z.max()),
                             truth_z=float(z[is_truth].max()) if is_truth.any() else np.nan,
                             truth_bh=bool(bh[is_truth].any()) if is_truth.any() else np.nan, bh_kmers="|".join(names[bh][:30])))
    return pd.DataFrame(rows)


def summarize_zhang(df):
    out = {}
    a = df[(df.group == "active_28") & df.primary]
    out["truth_called_primary_k (of %d)" % len(a)] = int(a.truth_bh.sum())
    isefa = a[a.enzyme == "ISEfa4"]
    out["ISEfa4_TTTAA_z"] = float(isefa.truth_z.iloc[0]) if len(isefa) else np.nan
    out["calls_in_active_primary_k_median"] = float(a.n_bh.median())
    for k in ZHANG_KS:
        n = df[(df.group == "no_signal_36") & (df.k == k)]
        d = n[n.reads_per_kmer >= MIN_DEPTH]
        out[f"null_runs_with_call_k{k} (of {len(n)})"] = int((n.n_bh > 0).sum())
        out[f"null_calls_k{k}"] = int(n.n_bh.sum())
        out[f"null_runs_with_call_k{k}_depth>={MIN_DEPTH} (of {len(d)})"] = int((d.n_bh > 0).sum())
        dn = df[(df.group == "denovo_14") & (df.k == k)]
        out[f"denovo_runs_with_call_k{k} (of {len(dn)})"] = int((dn.n_bh > 0).sum())
    return out


# ----------------------------------------------------------------------------- HT-PAMDA
def run_htpamda(mod, htp):
    sys.path.insert(0, str(htp))
    import kt_lib as K  # noqa: E402  (HT-PAMDA's own constants and helpers)

    counts = K.load_counts()
    ref = "original"
    floor = K.ht_floor(K.RATES[ref])
    rows, null_rows = [], []
    for e, (sample, _) in K.ENZYMES.items():
        hts = K.ht_scores(K.RATES[ref], sample)
        cleaved = K.cut_set(hts, ref, floor).to_numpy()
        strong = K.strong_set(hts, 480).to_numpy()
        for s in K.SECONDS:
            ctl = K.pooled_counts(counts, "control", K.LANES)
            exp = K.pooled_counts(counts, K.sample_key(e, s), K.LANES)
            obj = mod.pamSeqExp(ctl=ctl, exp=exp, position=K.ORIENTATION)
            t = obj.multikmerdict[K.PAMLEN].set_index("kmers").reindex(hts.index)
            z, bh = t["zscore"].to_numpy(float), t["is_statistically_cut"].to_numpy().astype(bool)
            cut = auto_cutoff(mod, obj, K.PAMLEN, K.MAX_SELECTED_FRACTION)
            auto = z >= cut
            pb, rb = prec_rec(bh, cleaved)
            pa, ra = prec_rec(auto, cleaved)
            rows.append(dict(enzyme=e, timepoint_s=s, n_cleaved=int(cleaved.sum()), auc_cleaved=auc(z, cleaved), auc_strong480=auc(z, strong),
                             n_bh=int(bh.sum()), prec_bh=pb, rec_bh=rb, n_auto=int(auto.sum()), prec_auto=pa, rec_auto=ra,
                             bh_not_cleaved="|".join(hts.index[bh & ~cleaved])))
    # null: same control library, two disjoint lane sets, both directions
    for a_lanes, b_lanes, tag in ((K.HALVES["A"], K.HALVES["B"], "A_vs_B"), (K.HALVES["B"], K.HALVES["A"], "B_vs_A")):
        ctl = K.pooled_counts(counts, "control", a_lanes)
        exp = K.pooled_counts(counts, "control", b_lanes)
        obj = mod.pamSeqExp(ctl=ctl, exp=exp, position=K.ORIENTATION)
        t = obj.multikmerdict[K.PAMLEN]
        cut = auto_cutoff(mod, obj, K.PAMLEN, K.MAX_SELECTED_FRACTION)
        null_rows.append(dict(test=tag, reads_per_kmer=float(t["exp_raw"].sum()) / len(t), n_bh=int(t["is_statistically_cut"].sum()),
                              n_auto=int((t["zscore"] >= cut).sum()), max_z=float(t["zscore"].max()), min_z=float(t["zscore"].min()),
                              z_gt4=int((t["zscore"] > 4).sum()), z_lt_m4=int((t["zscore"] < -4).sum())))
    return pd.DataFrame(rows), pd.DataFrame(null_rows)


def summarize_htpamda(df):
    out = {}
    out["auc_cleaved_mean"] = float(df.auc_cleaved.mean())
    out["auc_cleaved_min"] = float(df.auc_cleaved.min())
    out["auc_strong480_mean"] = float(df.auc_strong480.mean())
    out["bh_selected_total"] = int(df.n_bh.sum())
    out["bh_precision_pooled"] = float((df.prec_bh * df.n_bh).sum() / max(df.n_bh.sum(), 1))
    out["bh_recall_mean"] = float(df.rec_bh.mean())
    out["bh_false_calls (not cleaved)"] = int(sum(len(s.split("|")) for s in df.bh_not_cleaved if s))
    out["auto_selected_total"] = int(df.n_auto.sum())
    out["auto_precision_pooled"] = float((df.prec_auto * df.n_auto).sum() / max(df.n_auto.sum(), 1))
    out["auto_recall_mean"] = float(df.rec_auto.mean())
    return out


# ----------------------------------------------------------------------------- driver
def work(args):
    name, source, counts_dir, htp = args
    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        mod = load_variant(name, source, tmp)
        z = run_zhang(mod, counts_dir)
        z.insert(0, "variant", name)
        h = n = None
        if htp is not None:
            h, n = run_htpamda(mod, htp)
            h.insert(0, "variant", name)
            n.insert(0, "variant", name)
    return name, z, h, n, time.time() - t0


def git_show(ref):
    return subprocess.run(["git", "show", f"{ref}:tamipami/pam.py"], cwd=REPO, check=True, capture_output=True, text=True).stdout


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--orig-ref", default="09a686b", help="git ref holding the pre-fix pam.py (default: last release commit)")
    ap.add_argument("--orig-pam", help="path to a pre-fix pam.py instead of --orig-ref")
    ap.add_argument("--current-pam", default=str(REPO / "tamipami" / "pam.py"))
    ap.add_argument("--zhang-counts", default=str(ZHANG / "results" / "counts"))
    ap.add_argument("--htpamda-dir", default=str(HTP_DEFAULT), help="htpamda/tamipami_comparison")
    ap.add_argument("--out", default=str(HERE / "results"))
    ap.add_argument("--variants", nargs="*", default=VARIANTS, choices=VARIANTS)
    ap.add_argument("--jobs", type=int, default=3)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    orig = Path(args.orig_pam).read_text() if args.orig_pam else git_show(args.orig_ref)
    current = Path(args.current_pam).read_text()
    htp = Path(args.htpamda_dir)
    if not (htp / "kt_lib.py").exists():
        print(f"HT-PAMDA directory {htp} not found: running Zhang only", file=sys.stderr)
        htp = None
    elif not (htp / "results" / "counts" / "counts_by_lane.json").exists():
        print("HT-PAMDA counts_by_lane.json not found: running Zhang only", file=sys.stderr)
        htp = None
    sources = {v: variant_source(v, orig, current) for v in args.variants}
    jobs = [(v, sources[v], args.zhang_counts, str(htp) if htp else None) for v in args.variants]

    if args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            res = list(ex.map(work, jobs))
    else:
        res = [work(j) for j in jobs]
    res.sort(key=lambda r: VARIANTS.index(r[0]))
    for name, _, _, _, sec in res:
        print(f"{name}: {sec:.0f} s")

    zr = pd.concat([r[1] for r in res])
    zr.to_csv(out / "zhang_runs.csv", index=False)
    zs = pd.DataFrame({r[0]: summarize_zhang(r[1]) for r in res})
    zs.to_csv(out / "zhang_summary.csv")
    lines = ["ABLATION OF THE HAUCK-DONNER FIX", "", "Zhang TnpB screen (BH q <= 0.05)", zs.round(2).to_string(), ""]
    if htp is not None:
        hr = pd.concat([r[2] for r in res])
        hn = pd.concat([r[3] for r in res])
        hr.to_csv(out / "htpamda_rows.csv", index=False)
        hn.to_csv(out / "htpamda_null.csv", index=False)
        hs = pd.DataFrame({r[0]: summarize_htpamda(r[2]) for r in res})
        hs.to_csv(out / "htpamda_summary.csv")
        lines += ["HT-PAMDA example data, 9 comparisons, original rates (cleaved set = both spacers)", hs.round(3).to_string(), "",
                  "HT-PAMDA null: control lanes vs control lanes (any call is false)",
                  hn.round(2).to_string(index=False), "",
                  "HT-PAMDA BH calls that HT-PAMDA does not call cleaved (per enzyme/timepoint)"]
        for v in hr.variant.unique():
            x = hr[(hr.variant == v) & (hr.bh_not_cleaved != "")]
            lines.append(f"  {v}: " + ("none" if x.empty else "; ".join(f"{r.enzyme} {r.timepoint_s}s {r.bh_not_cleaved}" for r in x.itertuples())))
    (out / "report.txt").write_text("\n".join(lines) + "\n")
    record(out, __file__)
    print("\n".join(lines))
    print("\nwrote", out)


if __name__ == "__main__":
    main()
