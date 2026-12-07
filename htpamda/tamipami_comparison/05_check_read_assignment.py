#!/usr/bin/env python
"""
Step 5 (validation). Do the two demultiplexing routes assign the same reads?

HT-PAMDA assigns reads to samples with its own inline-barcode logic; TAMIPAMI is run on reads assigned by the Rust
demultiplexer (`ht_demux`). The total HT-PAMDA raw count per sample and timepoint (sum over PAMs and spacers, in
the published rate table) must equal the number of reads TAMIPAMI counted. Writes results/read_assignment_check.csv.
"""
import pandas as pd

from kt_lib import ENZYMES, HERE, LANES, RATES, TIMEPOINTS, load_counts, pooled_counts, sample_key
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from provenance import record  # noqa: E402

counts, rates = load_counts(), pd.read_csv(RATES["original"])
rows = []
for enzyme, (sample, _) in ENZYMES.items():
    for tp, (_, seconds) in TIMEPOINTS.items():
        ht = int(rates[rates.Sample == sample][f"Raw_Counts_{tp}"].sum())
        tam = sum(pooled_counts(counts, sample_key(enzyme, seconds), LANES).values())
        rows.append({"enzyme": enzyme, "timepoint_s": seconds, "htpamda_raw_count": ht, "tamipami_count": tam, "difference": ht - tam})
out = pd.DataFrame(rows)
out.to_csv(HERE / "results/read_assignment_check.csv", index=False)
print(out.to_string(index=False))
print("total reads:", out.tamipami_count.sum(), " total absolute difference:", out.difference.abs().sum())
record(Path(__file__).resolve().parent / "results", __file__)
