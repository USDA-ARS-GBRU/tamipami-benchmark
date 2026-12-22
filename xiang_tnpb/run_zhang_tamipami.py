#!/usr/bin/env python
"""
Run TAMIPAMI on the Xiang et al. TnpB TAM-depletion screen (PRJNA937454) and save the z-score histograms for inspection.

Data: 78 TnpB orthologs and one negative control (TAM_NC, SRR23592606) from an E. coli plasmid-interference screen
(Nature Biotechnology, doi 10.1038/s41587-023-01857-x). Every read is CCAG + random 5-mer + the target
GCTCGGAGATCATCATTGCG, so the TAM is 5' of the spacer (orientation 5prime). All runs use the same library and the same
control, so the 36 "no signal" systems act as same-preparation negatives.

Groups (runs.tsv):
  active_28      28 systems with a TAM in the paper (truth_tams.tsv, Extended Data Fig. 2; 4 or 5 nt)
  no_signal_36   36 systems with no TAM enrichment in the paper
  denovo_14      14 de novo systems; only logos in the paper, so no truth is used here
  control        TAM_NC, used as the control for every run

Steps
  1. count   merge each pair with bbmerge (as the CLI does) and count 5-mers next to the spacer; cached per run in
             results/counts/<run>.json, so reruns and interrupted runs resume. Runs whose FASTQs are missing are skipped.
  2. analyze TAMIPAMI (pamSeqExp) at k = 3, 4, 5. SELECTION RULE: TAMIPAMI's default (pamSeqExp.selected_mask: depleted by
             more than 0.10 at BH q <= 0.05 among the k-mers above the 50-read detection limit, at most the top 50%), so a run with
             nothing selected is reported as "no signal" and the degenerate set is built from the selected set. Two other rules are
             computed for comparison only: plain BH (q <= 0.05, z > 0; the is_statistically_cut column) and the old automatic
             cutoff (limit_cutoff(find_breakpoint, 0.5), which selects up to ~40% of k-mers).
             Also computes a re-implementation of the paper's own call (Laplace-smoothed log fold change, amplification
             variance from the k-mers whose frequency rose, depleted if z < -5; written from their Supplementary
             Information, so treat it as approximate) and, for the active_28 group, where the published TAM ranks.
  3. plot    per-run detail figures (histogram and ranked z-scores at k = 3, 4, 5) and contact sheets, 12 runs per page.
             Histogram: orange = selected (default rule), purple = plain BH only, grey = neither, black curve = N(0,1) scaled
             to the number of k-mers (the empirical null TAMIPAMI is meant to produce; a poor fit means BH is unreliable),
             dashed blue line = weakest selected k-mer, dotted line = old automatic cutoff, red triangles = published TAM (for a 4-nt TAM at k = 5, the four 5-mers that end in it).

Truth is a single "optimal" k-mer per enzyme, but the paper says 18 of the 28 TAMs are degenerate, so recall and precision
against it are not computed. Reported instead: the truth k-mer's rank and z-score, and whether it is selected, BH-significant, above the
automatic cutoff, called by the paper-style test, and covered by the degenerate set of the selected k-mers.

Usage (bbmerge.sh on PATH, e.g. the tamipami-benchmark environment):
    python xiang_tnpb/run_zhang_tamipami.py [--fastq-dir xiang_tnpb/tnpb_tam] [--jobs 3]
    python xiang_tnpb/run_zhang_tamipami.py --plot-only          # redraw figures from results/ without recomputing
    python xiang_tnpb/run_zhang_tamipami.py --enzymes ISDge10 ISTfu1 --no-degenerate
    python xiang_tnpb/run_zhang_tamipami.py --control pooled --out xiang_tnpb/results_pooled \\
        --counts-dir xiang_tnpb/results/counts          # sensitivity run: pooled no-signal control, same counts
Outputs in xiang_tnpb/results/: counts/, kmer_tables/<run>.csv.gz, summary.csv, report.txt, figures/.
"""
import argparse
import itertools
import json
import re
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
# The tamipami checkout to benchmark (or leave unset to use the installed package). Set TAMIPAMI_REPO to override.
REPO = Path(os.environ["TAMIPAMI_REPO"]).resolve() if os.environ.get("TAMIPAMI_REPO") else None
if REPO is not None:
    sys.path.insert(0, str(REPO))

SPACER = "GCTCGGAGATCATCATTGCG"
ORIENTATION = "5prime"
CONTROL_RUN = "SRR23592606"
KS = (3, 4, 5)
SHEET_KS = (4, 5)
GROUP_ORDER = ["active_28", "no_signal_36", "denovo_14"]
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "N": "[ACGT]", "V": "[ACG]", "R": "[AG]", "Y": "[CT]",
         "W": "[AT]", "S": "[CG]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]"}
ZHANG_Z = 5.0  # paper: depletion with logFC < -5 sigma

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from provenance import record  # noqa: E402


# ----------------------------------------------------------------------------- inputs
def load_runs(runs_tsv, truth_tsv):
    runs = pd.read_csv(runs_tsv, sep="\t", dtype={"run": str})
    truth = pd.read_csv(truth_tsv, sep="\t")
    runs["truth_tam"] = runs["enzyme"].str.replace("^TAM_", "", regex=True).map(dict(zip(truth.enzyme, truth.truth_tam)))
    runs["enzyme"] = runs["enzyme"].str.replace("^TAM_", "", regex=True)
    return runs


def fastq_pair(fastq_dir, run):
    f1, f2 = Path(fastq_dir) / f"{run}_1.fastq.gz", Path(fastq_dir) / f"{run}_2.fastq.gz"
    return (f1, f2) if f1.exists() and f2.exists() else None


# ----------------------------------------------------------------------------- step 1: counts
def count_run(args):
    run, fastq_dir, cache_dir = args
    cache = Path(cache_dir) / f"{run}.json"
    if cache.exists():
        return run, "cached"
    pair = fastq_pair(fastq_dir, run)
    if pair is None:
        return run, "missing"
    from tamipami.fastq import process
    t0 = time.time()
    counts, reads, guide = process(str(pair[0]), str(pair[1]), 5, SPACER, ORIENTATION)
    cache.write_text(json.dumps({"counts": counts, "merged_reads": reads, "guide_detections": guide}))
    return run, f"counted {reads:,} merged reads, {sum(counts.values()):,} with the spacer ({time.time() - t0:.0f} s)"


def load_counts(cache_dir, run):
    f = Path(cache_dir) / f"{run}.json"
    return json.loads(f.read_text()) if f.exists() else None


# ----------------------------------------------------------------------------- statistics helpers
def truth_kmers_at(truth_tam, k, all_kmers):
    """k-mers that carry the published TAM next to the spacer (5prime: the TAM is the k-mer's 3' end)."""
    if not isinstance(truth_tam, str) or len(truth_tam) > k:
        return set()
    return {m for m in all_kmers if m.endswith(truth_tam)}


def paper_style_z(ctl_raw, exp_raw):
    """The paper's depletion test, re-implemented from its Supplementary Information (approximate).

    logFC = log(freq_exp / freq_ctl) with Laplace smoothing; sampling variance 1/c_ctl + 1/c_exp; the amplification variance
    is the mean of logFC^2 - sampling variance over the k-mers whose frequency rose (assumed not depleted); z = logFC /
    sqrt(amplification + sampling variance). Depletion is z < -5 in the paper.
    """
    c, e = np.asarray(ctl_raw, float) + 1.0, np.asarray(exp_raw, float) + 1.0
    lfc = np.log((e / e.sum()) / (c / c.sum()))
    var_s = 1.0 / c + 1.0 / e
    up = lfc > 0
    amp = max(float(np.mean(lfc[up] ** 2 - var_s[up])), 0.0) if up.any() else 0.0
    return lfc / np.sqrt(amp + var_s)


def iupac_match(codes, kmer):
    return any(re.fullmatch("".join(IUPAC[c] for c in code), kmer) for code in codes)


def degenerate(selected, enabled):
    if not enabled or len(selected) < 1:
        return [], None
    from tamipami.degenerate import solve_degenerates
    try:
        res = solve_degenerates(sorted(selected))
        return list(res.codes), bool(res.proven_optimal)
    except Exception as exc:  # keep going, recorded in the output
        return [f"ERROR {type(exc).__name__}"], None


# ----------------------------------------------------------------------------- step 2: analysis
def analyze_run(args):
    run, enzyme, group, truth_tam, counts_dir, do_degenerate, pool_runs = args
    from tamipami.pam import MAX_SELECTED_FRACTION, pamSeqExp
    exp = load_counts(counts_dir, run)
    if pool_runs:  # pooled control: summed counts of the no-signal runs, leaving out this run itself
        from collections import Counter
        tot = Counter()
        for pr in pool_runs:
            if pr != run:
                tot.update(load_counts(counts_dir, pr)["counts"])
        ctl_counts = dict(tot)
    else:
        ctl_counts = load_counts(counts_dir, CONTROL_RUN)["counts"]
    obj = pamSeqExp(ctl=ctl_counts, exp=exp["counts"], position=ORIENTATION)
    rows, tables = [], []
    for k in KS:
        t = obj.multikmerdict[k].copy()
        z = t["zscore"].to_numpy(float)
        bh = t["is_statistically_cut"].to_numpy().astype(bool)
        chosen = np.asarray(obj.selected_mask(k), bool)  # TAMIPAMI's default selection
        auto = float(obj.limit_cutoff(k, obj.find_breakpoint(k), MAX_SELECTED_FRACTION))
        sel = z >= auto
        pz = paper_style_z(t["ctl_raw"], t["exp_raw"])
        pcall = pz < -ZHANG_Z
        names = t["kmers"].to_numpy()
        truth = truth_kmers_at(truth_tam, k, names)
        is_truth = np.isin(names, list(truth))
        # the z "cutoff" of a selection is its weakest member (nan when it is empty)
        bh_cut = float(z[bh].min()) if bh.any() else float("nan")
        sel_cut = float(z[chosen].min()) if chosen.any() else float("nan")
        t["is_selected"], t["selected_cutoff"] = chosen, sel_cut
        t["is_bh"], t["selected_auto"], t["paper_z"], t["paper_call"], t["is_truth"] = bh, sel, pz, pcall, is_truth
        t["bh_cutoff"], t["auto_cutoff"], t["k"], t["run"] = bh_cut, auto, k, run
        tables.append(t[["run", "k", "kmers", "ctl_raw", "exp_raw", "zscore", "p_adjust_BH", "is_selected", "selected_cutoff", "is_bh", "bh_cutoff", "auto_cutoff",
                         "selected_auto", "paper_z", "paper_call", "is_truth"]])
        order = np.argsort(-z, kind="stable")
        row = dict(run=run, enzyme=enzyme, group=group, control="pooled no-signal" if pool_runs else "TAM_NC", truth_tam=truth_tam if isinstance(truth_tam, str) else "", k=k,
                   n_kmers=len(t), reads_per_kmer=float(t["exp_raw"].sum()) / len(t), mu_left=float(t["mu_left"].iloc[0]),
                   sigma_left=float(t["sigma_left"].iloc[0]), max_z=float(z.max()), n_selected=int(chosen.sum()),
                   selected_cutoff=sel_cut, top_kmers_selected="|".join(names[order][chosen[order]][:10]), n_bh=int(bh.sum()),
                   min_q=float(t["p_adjust_BH"].min()), bh_cutoff=bh_cut, auto_cutoff=auto, n_auto=int(sel.sum()),
                   frac_auto=float(sel.mean()), n_paper_call=int(pcall.sum()), top_kmer=names[order[0]], top_z=float(z[order[0]]),
                   top_kmers_bh="|".join(names[order][bh[order]][:10]))
        if is_truth.any():
            ranks = pd.Series(z).rank(ascending=False, method="min").to_numpy()
            best = np.flatnonzero(is_truth)[np.argmax(z[is_truth])]
            row.update(truth_n_kmers=int(is_truth.sum()), truth_best_kmer=names[best], truth_best_z=float(z[best]),
                       truth_best_rank=int(ranks[best]), truth_any_selected=bool(chosen[is_truth].any()),
                       truth_any_bh=bool(bh[is_truth].any()),
                       truth_any_auto=bool(sel[is_truth].any()), truth_any_paper=bool(pcall[is_truth].any()),
                       top_is_truth=bool(is_truth[order[0]]))
        primary = len(truth_tam) if isinstance(truth_tam, str) else 5
        if k == primary:
            codes, proven = degenerate(set(names[chosen]), do_degenerate)  # default selection
            row.update(degenerate_selected="|".join(codes), n_degenerate=len(codes), degenerate_proven=proven)
            if is_truth.any() and codes and not codes[0].startswith("ERROR"):
                row["truth_covered_by_degenerate"] = any(iupac_match(codes, m) for m in names[is_truth])
        rows.append(row)
    return run, rows, pd.concat(tables)


# ----------------------------------------------------------------------------- step 3: figures
def _bins(z):
    lo, hi = np.floor(np.nanmin(z)) - 0.5, np.ceil(np.nanmax(z)) + 0.5
    return np.linspace(lo, hi, int(min(80, max(20, len(z) // 8))) + 1)


def hist_panel(ax, t, title, logy=False, legend=False):
    z = t["zscore"].to_numpy(float)
    ok = np.isfinite(z)
    z, bh, tr = z[ok], t["is_bh"].to_numpy(bool)[ok], t["is_truth"].to_numpy(bool)[ok]
    chosen = t["is_selected"].to_numpy(bool)[ok]
    bins = _bins(z)
    groups = [(~bh & ~chosen, "#9aa5b1", "not significant"), (bh & ~chosen, "#7570b3", "plain BH only"),
              (chosen, "#d95f02", "selected (default)")]
    ax.hist([z[m] for m, _, _ in groups], bins, stacked=True, color=[c for _, c, _ in groups], label=[n for _, _, n in groups])
    xs = np.linspace(bins[0], bins[-1], 300)
    ax.plot(xs, len(z) * (bins[1] - bins[0]) * np.exp(-xs ** 2 / 2) / np.sqrt(2 * np.pi), "k-", lw=0.8, label="N(0,1) null")
    sc = float(t["selected_cutoff"].iloc[0])
    if np.isfinite(sc):
        ax.axvline(sc, color="#1b6ca8", ls="--", lw=1.2, label="weakest selected")
    ax.axvline(float(t["auto_cutoff"].iloc[0]), color="#1b6ca8", ls=":", lw=0.8, alpha=0.6, label="old automatic cutoff (reference)")
    if tr.any():
        ax.plot(z[tr], np.zeros(tr.sum()), "v", color="red", ms=6, clip_on=False, label="published TAM", zorder=5)
    if logy:
        ax.set_yscale("log")
        ax.set_ylim(0.5, None)
    ax.set_title(title, fontsize=7.5, loc="left")
    ax.tick_params(labelsize=7)
    if legend:
        ax.legend(fontsize=6, frameon=False)


def rank_panel(ax, t, title):
    z = t["zscore"].to_numpy(float)
    order = np.argsort(-z, kind="stable")
    bh, tr = t["is_bh"].to_numpy(bool)[order], t["is_truth"].to_numpy(bool)[order]
    chosen = t["is_selected"].to_numpy(bool)[order]
    x = np.arange(1, len(z) + 1)
    ax.scatter(x[~bh & ~chosen], z[order][~bh & ~chosen], s=5, color="#9aa5b1")
    ax.scatter(x[bh & ~chosen], z[order][bh & ~chosen], s=7, color="#7570b3")
    ax.scatter(x[chosen], z[order][chosen], s=7, color="#d95f02")
    if tr.any():
        ax.scatter(x[tr], z[order][tr], s=22, marker="v", color="red", zorder=5)
    sc = float(t["selected_cutoff"].iloc[0])
    if np.isfinite(sc):
        ax.axhline(sc, color="#1b6ca8", ls="--", lw=1)
    ax.axhline(float(t["auto_cutoff"].iloc[0]), color="#1b6ca8", ls=":", lw=0.8, alpha=0.6)
    ax.axhline(0, color="k", lw=0.4)
    ax.set_xscale("log")
    ax.set_title(title, fontsize=7.5, loc="left")
    ax.set_xlabel("rank", fontsize=7)
    ax.tick_params(labelsize=7)


def panel_title(s, k):
    r = s[(s.run == s.run.iloc[0]) & (s.k == k)].iloc[0]
    tam = f" TAM {r.truth_tam}" if r.truth_tam else ""
    return (f"{r.enzyme}{tam}  k={k}\nselected {r.n_selected}/{r.n_kmers}  (BH {r.n_bh}, old auto {r.n_auto})  paper {r.n_paper_call}  "
            f"{r.reads_per_kmer:.0f} reads/k-mer")


def make_figures(out, summary, logy):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    figdir = out / "figures"
    tabs = {r: pd.read_csv(f) for r, f in ((p.name.split(".")[0], p) for p in (out / "kmer_tables").glob("*.csv.gz"))}
    summary = summary[summary.run.isin(tabs)]
    # per-run detail
    for run, s in summary.groupby("run", sort=False):
        t = tabs[run]
        grp, enz = s.group.iloc[0], s.enzyme.iloc[0]
        d = figdir / "detail" / grp
        d.mkdir(parents=True, exist_ok=True)
        fig, axes = plt.subplots(2, 3, figsize=(11, 5.6))
        for j, k in enumerate(KS):
            tk = t[t.k == k]
            hist_panel(axes[0, j], tk, panel_title(s, k), logy, legend=(j == 0))
            rank_panel(axes[1, j], tk, "ranked z-scores")
        axes[0, 0].set_ylabel("k-mers", fontsize=7)
        axes[1, 0].set_ylabel("z-score", fontsize=7)
        fig.suptitle(f"{enz} ({run}, {grp})", fontsize=9, x=0.01, ha="left")
        fig.tight_layout()
        fig.savefig(d / f"{enz}_{run}.png", dpi=130)
        plt.close(fig)
    # contact sheets: 12 runs per page, one PDF per group and k
    for grp in GROUP_ORDER:
        runs = [r for r in summary[summary.group == grp].run.unique()]
        if not runs:
            continue
        for k in SHEET_KS:
            with PdfPages(figdir / f"sheet_{grp}_k{k}.pdf") as pdf:
                for p in range(0, len(runs), 12):
                    fig, axes = plt.subplots(3, 4, figsize=(15, 9))
                    for ax, run in zip(axes.ravel(), runs[p:p + 12]):
                        s = summary[summary.run == run]
                        hist_panel(ax, tabs[run][tabs[run].k == k], panel_title(s, k), logy, legend=(ax is axes[0, 0]))
                    for ax in axes.ravel()[len(runs[p:p + 12]):]:
                        ax.axis("off")
                    fig.suptitle(f"{grp}, k = {k} (page {p // 12 + 1})", fontsize=10, x=0.01, ha="left")
                    fig.tight_layout()
                    pdf.savefig(fig)
                    fig.savefig(figdir / f"sheet_{grp}_k{k}_p{p // 12 + 1}.png", dpi=110)
                    plt.close(fig)


# ----------------------------------------------------------------------------- report
def write_report(out, summary):
    L = []
    for k in SHEET_KS:
        s = summary[summary.k == k]
        L.append(f"== k = {k} ==")
        for grp in GROUP_ORDER:
            g = s[s.group == grp]
            if g.empty:
                continue
            L.append(f"{grp}: {len(g)} runs; default selection: any call {int((g.n_selected > 0).sum())}, median {g.n_selected.median():.0f}, "
                     f"total {int(g.n_selected.sum())}; plain BH: any call {int((g.n_bh > 0).sum())}, median {g.n_bh.median():.0f}, "
                     f"total {int(g.n_bh.sum())}; paper-style calls median {g.n_paper_call.median():.0f}; (old automatic cutoff would "
                     f"select median {g.n_auto.median():.0f} = {100 * g.frac_auto.median():.0f}% of k-mers)")
            if "n_degenerate" in g and g.n_degenerate.notna().any():
                d = g.n_degenerate.dropna()
                L.append(f"  degenerate codes of the default selection at the primary k: median {d.median():.0f}, max {d.max():.0f}; "
                         f"proven optimal in {int((g.degenerate_proven == True).sum())} of {len(d)}")
            if grp == "active_28":
                tg = g[g.truth_best_rank.notna()]
                if len(tg):
                    L.append(f"  truth defined at this k for {len(tg)} runs: top-ranked k-mer is truth in {int(tg.top_is_truth.sum())}, "
                             f"truth selected in {int(tg.truth_any_selected.sum())}, plain BH in {int(tg.truth_any_bh.sum())}, "
                             f"paper-style call in {int(tg.truth_any_paper.sum())}, (old auto cutoff {int(tg.truth_any_auto.sum())}); "
                             f"median rank {tg.truth_best_rank.median():.0f}")
        L.append("")
    (out / "report.txt").write_text("\n".join(L))
    print("\n".join(L))


# ----------------------------------------------------------------------------- null calibration
def make_calibration(out, summary):
    """Is the z null calibrated? Pools z over the no-signal runs (same prep, same control, no true effect) and compares it
    with N(0,1): QQ plot, exceedance rates, and the SD of per-k-mer mean z across runs against what independent runs would give.

    A variance component for depth-independent library bias (z = d / sqrt(sigma^2 + se^2 + tau^2)) is only needed if the pooled
    null is over-dispersed (SD > 1, excess in the right tail). The empirical sigma already absorbs the bottleneck noise that
    sequencing depth cannot reduce (about 50,000 colonies are pooled per library, ~50 per 5-mer).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from statistics import NormalDist
    nd = NormalDist()
    L = ["Null calibration: pooled z of the no-signal runs against N(0,1)", ""]
    fig, axes = plt.subplots(1, len(KS), figsize=(11.5, 3.8))
    for ax, k in zip(axes, KS):
        negs = summary[(summary.group == "no_signal_36") & (summary.k == k)].run.tolist()
        if not negs:
            continue
        def tab(run, k=k):
            t = pd.read_csv(out / "kmer_tables" / f"{run}.csv.gz")
            return t[t.k == k].sort_values("kmers")

        Z = np.vstack([tab(r).zscore.to_numpy(float) for r in negs])
        z = np.sort(Z.ravel())
        n = z.size
        q = np.array([nd.inv_cdf((i + 0.5) / n) for i in range(n)])
        ax.plot(q, z, ".", ms=2, color="#1b6ca8")
        ax.plot([-4, 4.5], [-4, 4.5], "k-", lw=0.6)
        ax.set_title(f"k = {k}: {len(negs)} runs, {n:,} k-mers", fontsize=8, loc="left")
        ax.set_xlabel("N(0,1) quantile", fontsize=8)
        ax.set_ylabel("observed z", fontsize=8)
        ax.tick_params(labelsize=7)
        per_kmer = Z.mean(axis=0)
        L.append(f"k = {k}: {len(negs)} no-signal runs, {n:,} z-scores; mean {z.mean():.3f}, SD {z.std():.3f} (N(0,1): 0, 1)")
        for c in (2.0, 2.5, 3.0, 3.5):
            L.append(f"   fraction z > {c}: observed {np.mean(z > c):.5f}, N(0,1) {1 - nd.cdf(c):.5f}; count {int((z > c).sum())} vs {n * (1 - nd.cdf(c)):.1f}")
        L.append(f"   shared per-k-mer offset: SD of mean z across runs {per_kmer.std():.3f}; {Z.std() / np.sqrt(len(negs)):.3f} if runs were independent")
        top = pd.Series(per_kmer, index=tab(negs[0]).kmers.to_numpy())
        L.append("   largest mean z: " + ", ".join(f"{m} {v:+.2f}" for m, v in top.reindex(top.abs().sort_values(ascending=False).index).head(6).items()))
        s = summary[(summary.group == "no_signal_36") & (summary.k == k)]
        L.append(f"   default selection: {int((s.n_selected > 0).sum())} of {len(s)} runs with any call, {int(s.n_selected.sum())} calls in total")
        L.append(f"   plain BH: {int((s.n_bh > 0).sum())} of {len(s)} runs with any call, {int(s.n_bh.sum())} calls in total")
        L.append("")
    fig.tight_layout()
    (out / "figures").mkdir(exist_ok=True)
    fig.savefig(out / "figures" / "calibration_qq.png", dpi=140)
    plt.close(fig)
    (out / "calibration.txt").write_text("\n".join(L))
    print("\n".join(L))


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", default=str(HERE / "tnpb_tam"))
    ap.add_argument("--runs", default=str(HERE / "runs.tsv"))
    ap.add_argument("--truth", default=str(HERE / "truth_tams.tsv"))
    ap.add_argument("--out", default=str(HERE / "results"))
    ap.add_argument("--counts-dir", help="k-mer count cache; default <out>/counts. Share it between runs to skip re-merging")
    ap.add_argument("--control", choices=["TAM_NC", "pooled"], default="TAM_NC",
                    help="TAM_NC = the paper's negative control (SRR23592606). pooled = summed counts of the no-signal runs, "
                         "leaving out the run itself (averages out the single control's bottleneck noise and offsets)")
    ap.add_argument("--jobs", type=int, default=3, help="parallel runs (bbmerge is itself multithreaded)")
    ap.add_argument("--enzymes", nargs="*", help="only these enzymes (the control is always counted)")
    ap.add_argument("--no-degenerate", action="store_true", help="skip the degenerate-sequence solver")
    ap.add_argument("--logy", action="store_true", help="log scale for histogram counts")
    ap.add_argument("--plot-only", action="store_true", help="redraw figures from results/ without recomputing")
    a = ap.parse_args()
    out = Path(a.out)
    cdir = Path(a.counts_dir) if a.counts_dir else out / "counts"
    cdir.mkdir(parents=True, exist_ok=True)
    (out / "counts").mkdir(parents=True, exist_ok=True)
    (out / "kmer_tables").mkdir(exist_ok=True)

    if a.plot_only:
        summary = pd.read_csv(out / "summary.csv")
        make_figures(out, summary, a.logy)
        make_calibration(out, summary)
        return

    runs = load_runs(a.runs, a.truth)
    ctl_row = runs[runs.group == "control"]
    assert len(ctl_row) == 1 and ctl_row.run.iloc[0] == CONTROL_RUN, "runs.tsv must contain the control run"
    todo = runs[runs.group != "control"]
    if a.enzymes:
        todo = todo[todo.enzyme.isin(a.enzymes)]

    # 1. counts (control first)
    jobs = [(CONTROL_RUN, a.fastq_dir, cdir)] + [(r, a.fastq_dir, cdir) for r in todo.run]
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for run, msg in ex.map(count_run, jobs):
            print(f"{run}: {msg}", flush=True)
    if load_counts(cdir, CONTROL_RUN) is None:
        sys.exit(f"control run {CONTROL_RUN} is not available in {a.fastq_dir}")
    todo = todo[[load_counts(cdir, r) is not None for r in todo.run]]
    print(f"{len(todo)} runs to analyze", flush=True)

    # 2. analysis
    rows = []
    pool = None
    if a.control == "pooled":
        pool = [r for r in runs[runs.group == "no_signal_36"].run if load_counts(cdir, r) is not None]
        print(f"pooled control from {len(pool)} no-signal runs", flush=True)
        assert len(pool) >= 10, "too few no-signal runs counted for a pooled control"
    jobs = [(r.run, r.enzyme, r.group, r.truth_tam, cdir, not a.no_degenerate, pool) for r in todo.itertuples()]
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for run, rr, tab in ex.map(analyze_run, jobs):
            tab.to_csv(out / "kmer_tables" / f"{run}.csv.gz", index=False)
            rows += rr
            print(f"{run}: analyzed", flush=True)
    summary = pd.DataFrame(rows)
    old = out / "summary.csv"
    if old.exists() and a.enzymes:  # partial rerun: keep the other runs
        summary = pd.concat([pd.read_csv(old).query("run not in @summary.run"), summary])
    order = {g: i for i, g in enumerate(GROUP_ORDER)}
    summary = summary.sort_values(["group", "enzyme", "k"], key=lambda c: c.map(order) if c.name == "group" else c)
    summary.to_csv(old, index=False)
    record(out, __file__)
    write_report(out, summary)
    make_calibration(out, summary)

    # 3. figures
    make_figures(out, summary, a.logy)
    print(f"figures in {out / 'figures'}")


if __name__ == "__main__":
    main()
