#!/usr/bin/env python
"""
Figure 4: the degenerate-sequence solver. Everything is read from the existing solver benchmarks:

  a  Agreement with an independent exact oracle (degenerate_solver/results/oracle_summary.csv, selection "auto" rows and the
     JSONL instances): sets tested per group, sets for which the oracle proved the optimum, and sets for which TAMIPAMI's
     answer equals the proven optimum.
  b  Solve time against input size (degenerate_solver/results/oracle_*.jsonl).
  c  Planted-pattern check (degenerate_multi/*/summary.csv): the solver's codes against the planted degenerate set.
     This is not an accuracy test; "better" and "valid-different" are not errors (see degenerate_multi/README.md).

Usage (from the repository root):
    python figure4_solver/make_figure4.py
Writes figure4_solver/results/figure4_solver.{png,pdf,svg} (png at 300 dpi).
"""
import glob
import json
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
TEAL, BLUE, ORANGE, GREY = "#00997f", "#0072b2", "#e69f00", "#b5b5b5"
KCOL = {3: "#0072b2", 4: "#e69f00", 5: "#cc79a7"}


def letter(ax, s):
    ax.text(-0.17, 1.08, s, transform=ax.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left")


def load_instances():
    rows = []
    for f in sorted(glob.glob(str(REPO / "degenerate_solver/results/oracle_*.jsonl"))):
        for line in open(f):
            r = json.loads(line)
            r["file"] = Path(f).name
            rows.append(r)
    return pd.DataFrame(rows)


def panel_a(ax, inst):
    s = pd.read_csv(REPO / "degenerate_solver/results/oracle_summary.csv")
    s = s.groupby("group", sort=False)[["sets", "oracle_proven", "tamipami_matches_oracle"]].sum()
    order = list(s.index)
    y = np.arange(len(order))[::-1]
    ax.barh(y, s.sets, 0.62, color="#e3e3e3", label="sets tested")
    ax.barh(y, s.oracle_proven, 0.62, color=GREY, label="optimum proven by the oracle")
    ax.barh(y, s.tamipami_matches_oracle, 0.62, color=TEAL, label="TAMIPAMI equals the proven optimum")
    labs = [f"{g}\n{int(r.sets):,} sets, {int(r.oracle_proven):,} proven, {int(r.tamipami_matches_oracle):,} matched"
            for g, r in s.iterrows()]
    ax.set_yticks(y, labs, fontsize=7)
    ax.set_xscale("symlog", linthresh=10)
    ax.set_xlim(0, 3000)
    ax.set_xticks([0, 10, 100, 1000])
    ax.set_xticklabels(["0", "10", "100", "1,000"])
    ax.set_xlabel("Sets")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right", bbox_to_anchor=(1.0, -0.62))
    ax.text(1.0, -0.21, "Light grey beyond the darker bars: sets where the oracle\ndid not prove the optimum within 300 s per level (11 of 2,365,\nall dense); TAMIPAMI is not scored on them.",
            transform=ax.transAxes, fontsize=7, ha="right", va="top", color="#444444")
    return s


def panel_b(ax, inst):
    inst = inst[inst.t_tamipami.notna()]
    for k, g in inst.groupby("k"):
        ax.scatter(g.n + np.random.default_rng(0).uniform(-0.15, 0.15, len(g)), g.t_tamipami.clip(lower=0.003), s=7, alpha=0.4, lw=0, color=KCOL.get(k, GREY),
                   label=f"k = {int(k)}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Input k-mers (n)")
    ax.set_ylabel("TAMIPAMI solve time (s)")
    ax.legend(frameon=False, fontsize=8, markerscale=2.5, loc="upper left")


def panel_c(ax):
    files = sorted(glob.glob(str(REPO / "degenerate_multi/**/summary.csv"), recursive=True))
    d = pd.concat([pd.read_csv(f) for f in files]).drop_duplicates(["k", "m"]).sort_values(["k", "m"])
    cats = ["equivalent", "better", "valid-different", "worse", "invalid"]
    cols = [TEAL, BLUE, GREY, ORANGE, "#d55e00"]
    x = np.arange(len(d))
    bottom = np.zeros(len(d))
    for c, col in zip(cats, cols):
        v = 100 * d[c].to_numpy(float) / d["samples"].to_numpy(float)
        ax.bar(x, v, 0.62, bottom=bottom, color=col, label=c)
        bottom += v
    ax.set_xticks(x, [f"k = {int(r.k)}\nm = {int(r.m)}\nn={int(r.samples):,}" for r in d.itertuples()], fontsize=7)
    ax.set_ylabel("Instances (%)")
    ax.set_ylim(0, 100)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.text(0.0, -0.5, "All instances are exact covers (coverage check).", transform=ax.transAxes, fontsize=7.5)
    return d


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    inst = load_instances()
    fig = plt.figure(figsize=(12.4, 4.6), dpi=300)
    gs = fig.add_gridspec(1, 3, left=0.24, right=0.9, top=0.88, bottom=0.34, wspace=0.55, width_ratios=[1.2, 1, 1.2])
    a, b, c = (fig.add_subplot(gs[0, i]) for i in range(3))
    for ax, s in ((a, "a"), (b, "b"), (c, "c")):
        letter(ax, s)
    a.set_title("Exact oracle comparison", fontsize=9.5, loc="left", pad=4)
    b.set_title("Solve time", fontsize=9.5, loc="left", pad=4)
    c.set_title("Planted-pattern check", fontsize=9.5, loc="left", pad=4)
    panel_a(a, inst)
    panel_b(b, inst)
    panel_c(c)
    for _ax in fig.axes:
        sns.despine(ax=_ax, offset=3)
    for ext, kw in (("png", {"dpi": 300}), ("pdf", {}), ("svg", {})):
        fig.savefig(OUT / f"figure4_solver.{ext}", **kw)
    try:
        from provenance import record
        record(OUT, __file__)
    except Exception as e:
        print("provenance not recorded:", e)
    print("wrote", OUT / "figure4_solver.png")


if __name__ == "__main__":
    main()
