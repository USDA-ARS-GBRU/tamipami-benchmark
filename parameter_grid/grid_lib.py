"""Shared definitions for the parameter-grid analysis (Supplementary Table S7)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from tamipami import pam

REPO = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent / "results"
CACHE = OUT / "cache"

# ---- grid and rules, fixed before the grid was run ----------------------------------------------
MIN_DEPLETION = (0.0, 0.05, 0.10, 0.20, 0.30)
MIN_EXPECTED = (10, 25, 50, 100, 200)
Q = (0.01, 0.05, 0.10)
DEFAULT = (pam.MIN_DEPLETION, pam.MIN_EXPECTED, pam.SELECTION_Q)
CAP = pam.MAX_SELECTED_FRACTION
FAMILIES = ("own", "htpamda", "zhang", "null")
# columns of the TAMIPAMI k-mer table that the selection needs; none depends on the three parameters
COLS = ("ctl_raw", "exp_raw", "diff", "diff_se", "mu_left", "sigma_left", "zscore")


def cap_mask(df, k):
    """The 50% cap of pamSeqExp.selected_mask (independent of the grid parameters)."""
    obj = pam.pamSeqExp(multikmerdict={k: df})
    return df["zscore"].to_numpy(float) >= obj.top_fraction_cutoff(k, CAP)


def select(df, cap, min_depletion, min_expected, q):
    """Boolean mask of the selected k-mers: the package's own rule (pam.select_kmers, which recomputes BH over the
    tested k-mers) and the cap. An all-False mask is the empty call."""
    return pam.select_kmers(df, min_depletion=min_depletion, min_expected=min_expected, q=q) & cap


def save_tables(path, tables):
    """tables: list of (dataset_id, DataFrame). Float64 is kept exactly."""
    arrays = {c: np.concatenate([t[c].to_numpy(float) for _, t in tables]) for c in COLS}
    arrays["kmers"] = np.concatenate([t["kmers"].to_numpy().astype("U5") for _, t in tables])
    arrays["id"] = np.concatenate([np.full(len(t), i) for i, t in tables])
    arrays["package_default"] = np.concatenate([t["package_default"].to_numpy(bool) for _, t in tables])
    np.savez_compressed(path, **arrays)


def load_tables():
    """dataset_id -> k-mer table, from every cache file."""
    out = {}
    for f in sorted(CACHE.glob("*.npz")):
        with np.load(f) as z:
            df = pd.DataFrame({c: z[c] for c in z.files})
        for i, t in df.groupby("id", sort=False):
            out[int(i)] = t.reset_index(drop=True)
    return out
