"""
Shared definitions and helpers for the TAMIPAMI vs HT-PAMDA comparison.

Everything that defines the comparison (enzymes, timepoints, spacers, lane halves, thresholds,
bootstrap settings) is a constant in this file so the analysis cannot be tuned per result.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HT = Path(__file__).resolve().parents[1]  # htpamda/
HERE = Path(__file__).resolve().parent

# ---- design ---------------------------------------------------------------------------------
PAMLEN = 4
ORIENTATION = "3prime"
SPACERS = {"SPACER1": "GGGCACGGGCAGCTTGCCGG", "SPACER2": "GTCGCCCTCGAACTTCACCT"}
# enzyme -> (HT-PAMDA sample id, demultiplexed FASTQ prefix)
ENZYMES = {
    "SpCas9": ("sample_01", "expRW086_WT_SpCas9"),
    "SpG": ("sample_02", "expRW086_SpG"),
    "SpRY": ("sample_03", "expRW086_SpRY"),
}
# HT-PAMDA timepoint index (Raw_Counts_<n>) -> (sequencing pool, seconds)
TIMEPOINTS = {1: (10, 60), 2: (11, 480), 3: (12, 1920)}
SECONDS = [v[1] for v in TIMEPOINTS.values()]
LANES = [1, 2, 3, 4]
HALVES = {"A": [1, 3], "B": [2, 4]}  # technical-replicate lane halves

# ---- pre-specified analysis settings (do not tune) --------------------------------------------
LOD_CORRECTED = -3.89   # 95th percentile of the null simulation, NORMALIZATION_EFFECTS.md
MAX_SELECTED_FRACTION = 0.5  # TAMIPAMI default (--max_fraction)
# "strong cleavage": HT-PAMDA half-life at or below each experimental timepoint (k >= ln2/T) in BOTH spacers.
# Fixed in advance as the three timepoints, so no threshold is chosen from the results.
HALF_LIVES = [1920, 480, 60]
N_BOOT = 2000
SEED = 20260101

RATES = {
    "original": HT / "normalization_comparison/figures/rates_original.csv",   # unmodified `master`
    "corrected": HT / "normalization_comparison/figures/rates_corrected.csv",  # `proposed-fixes`
}


# ---- k-mer counts ---------------------------------------------------------------------------
def sample_key(enzyme=None, seconds=None):
    return "control" if enzyme is None else f"{enzyme}_{seconds}s"


def load_counts(path=HERE / "results/counts/counts_by_lane.json"):
    return json.loads(Path(path).read_text())


def pooled_counts(counts, key, lanes, spacers=tuple(SPACERS)):
    """Sum 4-mer counts for a sample over the chosen lanes and spacers."""
    total = {}
    for lane in lanes:
        for sp in spacers:
            for kmer, n in counts[key][str(lane)][sp]["counts"].items():
                total[kmer] = total.get(kmer, 0) + n
    return total


def tamipami(counts, enzyme, seconds, lanes=LANES, spacers=tuple(SPACERS)):
    """
    Run TAMIPAMI (control vs. one timepoint) on the chosen lanes/spacers.
    Returns the pamSeqExp object; its 4-mer table is obj.multikmerdict[4].
    The control uses the same lanes and spacers as the experiment.
    """
    from tamipami.pam import pamSeqExp

    ctl = pooled_counts(counts, "control", lanes, spacers)
    exp = pooled_counts(counts, sample_key(enzyme, seconds), lanes, spacers)
    return pamSeqExp(ctl=ctl, exp=exp, position=ORIENTATION)


def tamipami_table(obj):
    return obj.multikmerdict[PAMLEN].set_index("kmers")


def tamipami_selected(obj):
    """PAMs selected by TAMIPAMI's own default rule: depleted by more than MIN_DEPLETION at BH q <= 0.05 among the
    k-mers deep enough to test (MIN_EXPECTED reads), at most 50% of k-mers. Returns (set, weakest selected z)."""
    t = tamipami_table(obj)
    mask = obj.selected_mask(PAMLEN, None, MAX_SELECTED_FRACTION)
    z = float(t["zscore"][mask].min()) if mask.any() else float("nan")
    return set(t.index[mask]), z


# ---- HT-PAMDA scores ------------------------------------------------------------------------
def ht_scores(rates_csv, sample):
    """Per-PAM log10 rate constant for each spacer and their mean (HT-PAMDA averages spacers)."""
    df = pd.read_csv(rates_csv)
    df = df[df["Sample"] == sample].assign(log10k=lambda d: np.log10(d["Rate_Constant_k"]))
    wide = df.pivot(index="PAM", columns="Spacer", values="log10k")
    wide["mean"] = wide[["SPACER1", "SPACER2"]].mean(axis=1)
    return wide


def ht_floor(rates_csv):
    """Value HT-PAMDA assigns to non-positive fitted rates (the run's smallest positive rate)."""
    k = pd.read_csv(rates_csv)["Rate_Constant_k"]
    return float(np.log10(k.min()))


def cut_set(ht, reference, floor):
    """
    PAMs HT-PAMDA itself calls cleaved, required in BOTH spacers (code-native definitions):
      original  : fitted rate above the floor value (positive rate fit)
      corrected : log10 k above the null-simulation detection limit (LOD_CORRECTED)
    """
    thr = floor + 1e-9 if reference == "original" else LOD_CORRECTED
    return (ht["SPACER1"] > thr) & (ht["SPACER2"] > thr)


def strong_set(ht, half_life_s):
    """PAMs whose HT-PAMDA half-life is <= half_life_s (k >= ln2/T) in both spacers."""
    thr = np.log10(np.log(2) / half_life_s)
    return (ht["SPACER1"] > thr) & (ht["SPACER2"] > thr)


def is_ngg(pam):
    """SpCas9 canonical PAM: NGG (positions 2-3 of the 4-nt PAM adjacent to the spacer)."""
    return pam[1:3] == "GG"


# ---- statistics -----------------------------------------------------------------------------
def boot_indices(n, rng, n_boot=N_BOOT):
    return rng.integers(0, n, size=(n_boot, n))


def boot_ci(stat, idx, level=0.95):
    """Percentile CI of stat(i) over bootstrap resamples idx (rows of PAM indices); nan-safe."""
    vals = np.array([stat(i) for i in idx], dtype=float)
    vals = vals[np.isfinite(vals)]
    lo, hi = np.quantile(vals, [(1 - level) / 2, 1 - (1 - level) / 2])
    return float(lo), float(hi)
