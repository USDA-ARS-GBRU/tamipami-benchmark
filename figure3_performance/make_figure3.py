#!/usr/bin/env python
"""
Figure 3: how well TAMIPAMI's default selection performs. Everything is read from the result files of the other benchmarks in
this repository; nothing is recomputed here (rerun those analyses first if their inputs change).

  a, b  HT-PAMDA concordance (htpamda/tamipami_comparison/results/set_recovery.csv, original rates): how well the
        z-scores rank the HT-PAMDA cleaved set (ROC-AUC) and the default selection's precision and recall against it,
        for SpCas9, SpG and SpRY at the three HT-PAMDA timepoints.
  c     Xiang et al. TnpB/IS200/IS605 screen (xiang_tnpb/results/summary.csv): published TAM called in the 28 systems that
        have one, and runs with a call among the 36 same-library no-signal runs, default selection vs plain BH.
  d     Negative controls (null_control/results/null_real_lab_controls.csv): k-mers called when a control library is
        treated as the cut library, for the six directed pairs of the three RTW574 libraries.
  e, f  Detection limit (downsampling/results/downsampling_summary.csv): recall and precision of the default selection
        against the published motif as the experimental library is subsampled.

Usage (from the repository root):
    python figure3_performance/make_figure3.py
Writes figure3_performance/results/figure3_performance.{png,pdf,svg} (png at 300 dpi) and figure3_panel_c_counts.csv.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
OUT = HERE / "results"
sys.path.insert(0, str(REPO))
import seaborn as sns
sns.set_theme(style="ticks", context="paper", rc={
    "font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "svg.fonttype": "none", "pdf.fonttype": 42,
    "font.size": 9, "axes.linewidth": 0.8, "axes.edgecolor": "#333333", "axes.labelcolor": "#1a1a1a",
    "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#ebebeb", "grid.linewidth": 0.6, "axes.axisbelow": True,
    "xtick.color": "#333333", "ytick.color": "#333333", "legend.frameon": False})
INK, GREY = "#1a1a1a", "#8c8c8c"
TEAL, ORANGE, BLUE = "#00997f", "#e69f00", "#0072b2"     # Okabe-Ito
ENZ = {"SpCas9": TEAL, "SpG": BLUE, "SpRY": ORANGE}
TIMES = [60, 480, 1920]
DS_COLORS = {"SpCas9": "#00997f", "AsCas12a": "#0072b2", "LbCas12a": "#56b4e9",
             "BrCas12b": "#d55e00", "Cas12i1": "#cc79a7", "AmaTnpB": "#4d4d4d"}


def letter(ax, s):
    ax.text(-0.17, 1.08, s, transform=ax.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left")


def htpamda(ax_auc, ax_pr):
    """a: ROC-AUC of the z-scores against the PAMs HT-PAMDA calls strongly cleaved (half-life <= 480 s in both spacers), with an
    inset for SpCas9 against the canonical NGG set (a reference that does not come from HT-PAMDA). b: precision and recall of the
    default selection against the HT-PAMDA cleaved set."""
    res = REPO / "htpamda/tamipami_comparison/results"
    d = pd.read_csv(res / "set_recovery.csv")
    d = d[d.reference == "original"]
    st = pd.read_csv(res / "strong_cleavage_halflife.csv")
    st = st[(st.reference == "original") & (st.half_life_le_s == 480)]
    x = np.arange(len(TIMES))
    for enz, col in ENZ.items():
        r = d[d.enzyme == enz].set_index("timepoint_s").loc[TIMES]
        off = (list(ENZ).index(enz) - 1) * 0.07
        t = st[st.enzyme == enz].set_index("timepoint_s").loc[TIMES]
        ax_auc.errorbar(x + off, t.roc_auc, yerr=[t.roc_auc - t.roc_auc_lo, t.roc_auc_hi - t.roc_auc], color=col, marker="o", ms=4.5,
                        lw=1.4, capsize=2, label=f"{enz} (n = {int(t.n_strong.iloc[0])})")
        ax_pr.plot(x + off, r.recall, color=col, marker="o", ms=4.5, lw=1.4)
        ax_pr.plot(x + off, r.precision, color=col, marker="o", ms=4.5, lw=1.4, ls="--", mfc="white")
    for ax in (ax_auc, ax_pr):
        ax.set_xticks(x, [f"{t} s" for t in TIMES])
        ax.set_xlabel("HT-PAMDA timepoint")
        ax.set_xlim(-0.3, 2.3)
    ax_auc.set_ylabel("ROC-AUC vs. strongly cleaved PAMs")
    ax_auc.set_ylim(0.85, 1.005)
    ax_auc.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.5), fontsize=7.5, handletextpad=0.4, title="half-life \u2264 480 s", title_fontsize=7.5)
    # inset: SpCas9 against canonical NGG
    cp = pd.read_csv(res / "canonical_pam_spcas9.csv")
    cp = cp[cp.method == "TAMIPAMI default selection"].set_index("timepoint_s").loc[[60.0, 480.0, 1920.0]]
    ins = ax_auc.inset_axes([0.5, 0.05, 0.47, 0.27])
    ins.plot(x, cp.recall, color=TEAL, marker="o", ms=3.5, lw=1.2)
    ins.plot(x, cp.precision, color=TEAL, marker="o", ms=3.5, lw=1.2, ls="--", mfc="white")
    ins.set_xticks(x, ["60", "480", "1920"])
    ins.set_yticks([0, 0.5, 1])
    ins.set_ylim(0, 1.08)
    ins.tick_params(labelsize=6.5, length=2)
    ins.set_title("SpCas9 vs. canonical NGG (n = 16)", fontsize=6.5, pad=2)
    ins.grid(False)
    ins.text(0.04, 0.2, "recall (solid)\nprecision (dashed)", fontsize=6, ha="left", va="center", transform=ins.transAxes)
    ax_pr.set_ylabel("Default selection")
    ax_pr.set_ylim(0, 1.05)
    ax_pr.plot([], [], color=INK, marker="o", ms=4.5, lw=1.4, label="recall")
    ax_pr.plot([], [], color=INK, marker="o", ms=4.5, lw=1.4, ls="--", mfc="white", label="precision")
    ax_pr.legend(frameon=False, loc="lower right", fontsize=8, handletextpad=0.4)
    return d


def xiang(ax):
    s = pd.read_csv(REPO / "xiang_tnpb/results/summary.csv")
    act = s[(s.group == "active_28") & (s.k == s.truth_tam.str.len())]  # each system scored at the length of its own published TAM
    neg = s[s.group == "no_signal_36"]
    n_act, n_neg = len(act), neg.run.nunique()
    rows = [("Published TAM\ncalled (28\nsystems)", int(act.truth_any_selected.sum()), int(act.truth_any_bh.sum()), n_act)]
    for k in (3, 4, 5):
        g = neg[neg.k == k]
        rows.append((f"No-signal\nruns with\na call, k = {k}", int((g.n_selected > 0).sum()), int((g.n_bh > 0).sum()), n_neg))
    xs = np.array([0, 1.5, 2.5, 3.5])
    w = 0.38
    for i, (lab, nd, nb, n) in enumerate(rows):
        for j, (val, col, nm) in enumerate(((nd, TEAL, "default selection"), (nb, "#b5b5b5", "plain BH (q \u2264 0.05)"))):
            ax.bar(xs[i] + (j - 0.5) * w, 100 * val / n, w, color=col, label=nm if i == 0 else None)
            ax.text(xs[i] + (j - 0.5) * w, 100 * val / n + 2, f"{val}/{n}", ha="center", va="bottom", fontsize=7, rotation=90)
    ax.set_xticks(xs, [r[0] for r in rows], fontsize=7.5)
    ax.set_ylabel("Runs (%)")
    ax.set_ylim(0, 128)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.legend(frameon=False, fontsize=8, loc="upper right", ncol=1, bbox_to_anchor=(1.02, 1.04))
    return rows


def negctl(ax):
    n = pd.read_csv(REPO / "null_control/results/null_real_lab_controls.csv")
    rng = np.random.default_rng(0)
    for i, k in enumerate((3, 4, 5)):
        g = n[n.k == k]
        for j, (col, c, face) in enumerate((("n_selected", TEAL, TEAL), ("n_bh_hits", "#6e6e6e", "white"))):
            x = i + (j - 0.5) * 0.34 + rng.uniform(-0.07, 0.07, len(g))
            ax.scatter(x, g[col], s=26, color=c, facecolor=face, lw=1.2, zorder=3, label=("default selection" if j == 0 else "plain BH") if i == 0 else None)
    ax.set_xticks(range(3), ["k = 3", "k = 4", "k = 5"])
    ax.set_ylabel("k-mers called (per control pair)")
    ax.set_ylim(-0.7, 12.5)
    ax.set_xlim(-0.6, 2.6)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    sim = pd.read_csv(REPO / "null_control/results/null_simulated_summary.csv")
    txt = (f"Panel d: {len(n.run.unique())} directed pairs of RTW574 libraries. Simulated nulls ({int(sim.replicates.sum()):,} runs): "
           f"at most {sim.mean_false_positives.max():.3f} (default) and {sim.bh_mean_false_positives.max():.3f} (plain BH) false k-mers per run, mean over replicates.")
    ax.figure.text(0.065, 0.035, txt, fontsize=7.5, va="bottom", ha="left", color=INK)


def downsampling(ax_r, ax_p):
    d = pd.read_csv(REPO / "downsampling/results/downsampling_summary.csv")
    for name, g in d.groupby("experiment"):
        enz = g.enzyme.iloc[0]
        base = enz.split(" (")[0]
        label = f"{enz} ({g.motif.iloc[0]}, k = {int(g.k.iloc[0])})"
        g = g.sort_values("reads_per_kmer")
        ls = "--" if enz.endswith("(exp 2)") else "-"
        for ax, m in ((ax_r, "recall_default"), (ax_p, "precision_default")):
            ax.plot(g.reads_per_kmer, g[m + "_mean"], color=DS_COLORS.get(base, GREY), lw=1.4, ls=ls, label=label if ax is ax_r else None)
    for ax, t in ((ax_r, "Recall of published motif"), (ax_p, "Precision of default selection")):
        ax.set_xscale("log")
        ax.set_xlabel("Experimental reads per k-mer")
        ax.set_ylabel(t)
        ax.set_ylim(-0.02, 1.04)
    ax_r.legend(frameon=False, fontsize=6.5, loc="lower right", handlelength=1.6)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(12.4, 7.6), dpi=300)
    gs = fig.add_gridspec(2, 3, left=0.065, right=0.99, top=0.95, bottom=0.14, wspace=0.34, hspace=0.62)
    axes = {c: fig.add_subplot(gs[i // 3, i % 3]) for i, c in enumerate("abcdef")}
    for c, ax in axes.items():
        letter(ax, c)
    htpamda(axes["a"], axes["b"])
    rows = xiang(axes["c"])
    negctl(axes["d"])
    downsampling(axes["e"], axes["f"])
    axes["a"].set_title("HT-PAMDA data: ranking strongly cleaved PAMs", fontsize=9.5, loc="left", pad=4)
    axes["b"].set_title("HT-PAMDA data: selection vs. cleaved set", fontsize=9.5, loc="left", pad=4)
    axes["c"].set_title("Xiang et al. TnpB screen data", fontsize=9.5, loc="left", pad=4)
    axes["d"].set_title("Negative controls", fontsize=9.5, loc="left", pad=4)
    axes["e"].set_title("Detection limit: recall", fontsize=9.5, loc="left", pad=4)
    axes["f"].set_title("Detection limit: precision", fontsize=9.5, loc="left", pad=4)
    for _ax in fig.axes:
        sns.despine(ax=_ax, offset=3)
    for ext, kw in (("png", {"dpi": 300}), ("pdf", {}), ("svg", {})):
        fig.savefig(OUT / f"figure3_performance.{ext}", **kw)
    pd.DataFrame(rows, columns=["panel_c_group", "default_selection", "plain_bh", "n_runs"]).to_csv(OUT / "figure3_panel_c_counts.csv", index=False)
    try:
        from provenance import record
        record(OUT, __file__)
    except Exception as e:  # provenance is optional for a plotting script
        print("provenance not recorded:", e)
    print("wrote", OUT / "figure3_performance.png")


if __name__ == "__main__":
    main()
