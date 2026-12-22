#!/usr/bin/env python
"""
Figure 2: TAMIPAMI results for the six nucleases tested in the lab (SpCas9, AsCas12a, LbCas12a, BrCas12b, Cas12i1, AmaTnpB).

Each panel has
  left   sequence logo of the k-mers in TAMIPAMI's default selection, with the degenerate (IUPAC) set below it
  right  all k-mers ranked by z-score (rank on a log axis), selected k-mers filled, k-mers that match the published
         motif ringed in black, so that recovery of the motif and the extra selected k-mers are both visible.
There is no hand-set cutoff line: the default selection is a significance and depletion rule, not a z-score threshold.

Run 01_run_tamipami.py first. Usage (from the repository root):
    python figure2_validation/02_make_figure2.py
Writes figure2_validation/results/figure2_validation.{png,pdf,svg} (300 dpi png).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import logomaker
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
import seaborn as sns
sns.set_theme(style="ticks", context="paper", rc={
    "font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "svg.fonttype": "none", "pdf.fonttype": 42,
    "font.size": 10, "axes.linewidth": 0.8, "axes.edgecolor": "#333333", "axes.labelcolor": "#1a1a1a",
    "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#ebebeb", "grid.linewidth": 0.6, "axes.axisbelow": True,
    "xtick.color": "#333333", "ytick.color": "#333333", "legend.frameon": False})

# panel order and which SpCas9 experiment is shown (experiment 2 is a replicate on the same control and is in the summary)
PANELS = [("SpCas9", "1"), ("AsCas12a", "4"), ("LbCas12a", "7"), ("BrCas12b", "5"), ("Cas12i1", "6"), ("AmaTnpB", "3")]
SITE = {"3prime": "PAM 3\u2032 of the target", "5prime": "PAM 5\u2032 of the target"}
TEAL, GREY, INK = "#00997f", "#b5b5b5", "#1a1a1a"


IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "N": "[ACGT]", "V": "[ACG]", "R": "[AG]", "Y": "[CT]", "W": "[AT]", "S": "[CG]",
         "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]"}


def motif_hits(kmers, motif):
    """k-mers matching the published motif as it reads at this length (recomputed here so the circles can never be stale)."""
    rx = re.compile("".join(IUPAC[c] for c in motif) + "$")
    return kmers.map(lambda m: bool(rx.match(m)))


def logo(ax, kmers, orientation):
    mat = logomaker.alignment_to_matrix(sequences=kmers, to_type="probability", pseudocount=0)
    mat.index = np.arange(1, len(mat) + 1)
    logomaker.Logo(mat, ax=ax, color_scheme="colorblind_safe")
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.5, 1])
    ax.set_xticks(mat.index)
    ax.set_ylabel("Proportion", fontsize=9)
    ax.tick_params(labelsize=8, length=2)
    ax.grid(False)
    sns.despine(ax=ax, offset=3, trim=True)
    lab = "position (from the 5\u2032 end)"
    ax.set_xlabel(lab, fontsize=8)


def rank_plot(ax, df, k):
    d = df.sort_values("zscore", ascending=False).reset_index(drop=True)
    x = np.arange(1, len(d) + 1)
    sel, mot = d["selected_default"].to_numpy(bool), d["published_motif"].to_numpy(bool)
    sns.scatterplot(x=x[~sel], y=d.loc[~sel, "zscore"], s=9, color=GREY, linewidth=0, zorder=2, label="not selected", ax=ax)
    sns.scatterplot(x=x[sel], y=d.loc[sel, "zscore"], s=20, color=TEAL, linewidth=0, zorder=3, label="selected", ax=ax)
    ax.scatter(x[mot], d.loc[mot, "zscore"], s=46, facecolor="none", edgecolor=INK, lw=0.9, zorder=4, label="published motif")
    ax.get_legend() and ax.get_legend().remove()
    ax.set_xscale("log")
    ax.set_xlabel(f"{k}-mer rank by z-score", fontsize=9)
    ax.set_ylabel("z-score", fontsize=9)
    ax.tick_params(labelsize=8, length=2)
    sns.despine(ax=ax, offset=3)
    ax.axhline(0, color="#888", lw=0.5, zorder=1)
    lab = d[mot | (d.index < 3) & sel]  # every published-motif k-mer plus the top selected ones
    offs = [(6, 4), (-6, -12), (6, 4), (6, -12)]
    for n, r in enumerate(lab.itertuples()):
        ox, oy = offs[n % len(offs)]
        ax.annotate(r.kmers, (x[r.Index], r.zscore), xytext=(ox, oy), textcoords="offset points", fontsize=7, color=INK,
                    ha="left" if ox > 0 else "right")


def main():
    summ = pd.read_csv(OUT / "selection_summary.csv", dtype={"experiment": str})
    summ = summ[summ.shown_in_figure]
    fig = plt.figure(figsize=(12.4, 7.4), dpi=300)
    outer = fig.add_gridspec(2, 3, left=0.045, right=0.99, top=0.97, bottom=0.06, wspace=0.16, hspace=0.30)
    letters = "abcdef"
    for i, (enzyme, exp) in enumerate(PANELS):
        s = summ[(summ.enzyme == enzyme) & (summ.experiment == exp)].iloc[0]
        df = pd.read_csv(OUT / "tables" / f"exp{exp}_{enzyme}_k{int(s.k)}.csv")
        df["published_motif"] = motif_hits(df["kmers"], s.motif_at_k)
        inner = outer[i // 3, i % 3].subgridspec(3, 2, width_ratios=[1, 1.45], height_ratios=[0.17, 1, 0.5], wspace=0.42, hspace=0.62)
        axh, axl = fig.add_subplot(inner[0, :]), fig.add_subplot(inner[1, 0])
        axr, axt = fig.add_subplot(inner[1:, 1]), fig.add_subplot(inner[2, 0])
        sel = df.loc[df.selected_default, "kmers"].tolist()
        if sel:
            logo(axl, sel, s.orientation)
        else:
            axl.axis("off")
        rank_plot(axr, df, int(s.k))
        axt.axis("off")
        axh.axis("off")
        codes = s.degenerate_set if isinstance(s.degenerate_set, str) else ""
        shown = codes if (s.n_degenerate <= 3 and len(codes) <= 13) else f"{s.n_degenerate} sequences"
        axt.text(0, 0.78, f"{int(s.n_selected)} of {int(s.n_kmers)} k-mers selected", fontsize=9, va="top", transform=axt.transAxes)
        axt.text(0, 0.28, f"IUPAC set: {shown}", fontsize=9, va="top", transform=axt.transAxes, fontweight="bold", color=TEAL)
        axh.text(0, 0.5, letters[i], fontsize=16, fontweight="bold", va="center", ha="left", transform=axh.transAxes)
        axh.text(0.06, 0.5, f"{enzyme}  ({SITE[s.orientation]}, {int(s.k)}-mers)", fontsize=11, fontweight="bold", va="center", ha="left", transform=axh.transAxes)
        if i == 0:
            axr.legend(fontsize=8, frameon=False, loc="center right", handletextpad=0.3, borderaxespad=0.2)
    for ext, kw in (("png", {"dpi": 300}), ("pdf", {}), ("svg", {})):
        fig.savefig(OUT / f"figure2_validation.{ext}", **kw)
    print("wrote", OUT / "figure2_validation.png")


if __name__ == "__main__":
    main()
