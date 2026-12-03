# TAMIPAMI vs HT-PAMDA: agreement on the PAMs that are cleaved

> **Status (3 Dec 2026).** `results/` was regenerated with TAMIPAMI v0.5.0's default selection (BH, minimum depletion 0.10,
> detection limit 50). The numbers quoted in the text and tables below were produced with v0.4.1 and its automatic
> z-score cutoff and have not been updated yet; `results/SUMMARY.md` is current. With the new default, TAMIPAMI selects more PAMs
> at later timepoints (for SpCas9, 34 at 480 s and 53 at 1920 s, against 22 and 33 before), so recall rises and precision against
> the strong sets falls.


This folder compares the PAMs that TAMIPAMI selects from one control-vs-experiment sequencing comparison with the PAMs
that HT-PAMDA (Walton et al., *Science* 2020) calls cleaved from a time course, using the HT-PAMDA example data for WT SpCas9,
SpG and SpRY. HT-PAMDA is the reference. Everything can be regenerated from the repository's FASTQs. Tables are generated
by `06_summary_tables.py` into [`results/SUMMARY.md`](results/SUMMARY.md); the numbers below are copied from them.

Four analyses are reported:

1. **Selection precision.** Is every PAM TAMIPAMI selects also called cleaved by HT-PAMDA?
2. **Strong-PAM recovery on disjoint reads.** TAMIPAMI on one half of the lanes, HT-PAMDA on the other half.
3. **Canonical SpCas9 PAM (NGG).** A reference that does not come from HT-PAMDA.
4. **Strong-PAM recovery at three stringencies**, on the full data.

## Summary

We compared the PAMs identified by TAMIPAMI with those called by HT-PAMDA on the published HT-PAMDA example data (WT SpCas9, SpG
and SpRY; two spacers; single-end 65-nt reads). TAMIPAMI was run on the control library and one timed sample (60, 480 or
1920 s) using its default automatic z-score cutoff, which is learned from the data (a two-cluster split of the z-scores with the cutoff at the density minimum between the clusters, raised if needed so that at most 50% of k-mers are selected) and is not based on a p-value or false-discovery-rate threshold. HT-PAMDA rate constants were obtained from the
unmodified HT-PAMDA code on the same reads and all four samples. A PAM was considered cleaved if HT-PAMDA fitted a positive rate in both
spacers, and strongly cleaved if its half-life was 480 s or less in both spacers. Agreement was quantified as precision, recall and
ROC-AUC of TAMIPAMI against these sets, with 95% bootstrap confidence intervals over the 256 four-nucleotide PAMs. To avoid
shared sampling noise, TAMIPAMI on lanes 1 and 3 was also compared with HT-PAMDA on lanes 2 and 4, and the reverse.

Every PAM that TAMIPAMI selected was also called cleaved by HT-PAMDA (precision 1.00 in 8 of 9 enzyme-timepoint
comparisons and 0.99 in the ninth). TAMIPAMI's z-scores separated strongly cleaved PAMs (half-life 480 s or less) with
ROC-AUC 0.90-1.00 for every enzyme and timepoint, and its selection at 480 s recovered all of them (recall 1.00 for SpCas9, SpG and SpRY).
On disjoint reads, ROC-AUC was 0.99-1.00 and recall 0.97-1.00 at 480 s. For SpCas9, the only enzyme with a reference independent of HT-PAMDA,
TAMIPAMI's 60 s selection was exactly the 16 NGG PAMs. TAMIPAMI selects progressively weaker PAMs at later timepoints, so
the timepoint sets the stringency: precision against the half-life 480 s or less set falls from 0.73-1.00 at 60 s to 0.21-0.55 at 1920 s,
while at 480 s the selection closely matches HT-PAMDA's set with half-life up to 1920 s (precision 0.98-1.00, recall 0.76-1.00).
The sets are defined by HT-PAMDA and are small (5-50 PAMs), so these results measure agreement with HT-PAMDA and not absolute accuracy.

## What is compared

| | HT-PAMDA | TAMIPAMI |
|---|---|---|
| Input | 4 samples: control + 3 timepoints | 2 samples: control library + one timed sample |
| Score per 4-nt PAM | first-order rate constant *k*, fit over all timepoints | z-score of CLR depletion (control vs. experiment) |
| Per enzyme | 1 ranking (mean log10 *k* over the 2 spacers) | 3 rankings: 60, 480 and 1920 s |

Enzymes: WT SpCas9 (`sample_01`), SpG (`sample_02`), SpRY (`sample_03`). 3 enzymes x 3 timepoints = **9 comparisons**, all reported.

**HT-PAMDA reference tables.** `original` is the output of the unmodified HT-PAMDA code (`master`, `f215a53`;
`figures/normalization_comparison/rates_original.csv`) and is the primary reference. `corrected` is the output of branch
`proposed-fixes` (`5472048`), which applies the top-N enrichment normalization (`NORMALIZATION_EFFECTS.md`); it is
shown as a sensitivity check. The lane-split runs use the unmodified code only.

## Definitions (constants in `kt_lib.py`)

| Term | Definition |
|---|---|
| TAMIPAMI selection | TAMIPAMI's own default: automatic cutoff (`find_breakpoint`, then `limit_cutoff` with `--max_fraction` 0.5, which did not bind), PAMs with z >= cutoff. The cutoff (z = 4.2-9.9) is in `set_recovery.csv` |
| Cleaved set | PAMs HT-PAMDA calls cleaved in **both** spacers (original: fitted rate above the floor value; corrected: log10 *k* above -3.89, the 95th percentile of the null simulation in `NORMALIZATION_EFFECTS.md`) |
| Strong set | PAMs with an HT-PAMDA half-life <= T (k >= ln2/T) in both spacers, T = 1920, 480 and 60 s (the three timepoints) |
| Precision, recall | Of TAMIPAMI's selected PAMs, the fraction in the HT-PAMDA set; of the HT-PAMDA set, the fraction TAMIPAMI selected |
| ROC-AUC | Of the TAMIPAMI z-score against membership of the HT-PAMDA set; needs no cutoff |
| Confidence intervals | 95%, 2,000 bootstrap resamples of the 256 PAMs, seeded |
| Cross-split | TAMIPAMI on lane half A (lanes 1, 3) against HT-PAMDA on half B (lanes 2, 4), and the reverse; the mean is reported. The two sides share no reads. HT-PAMDA's own A-vs-B Jaccard on the same set is reported alongside |
| Canonical PAM | SpCas9 only: NGG, the known SpCas9 PAM |

## Results

### 1. Selection precision against the HT-PAMDA cleaved set (original rates)

Precision / recall of TAMIPAMI's default selection (number selected). Cleaved-set size: SpCas9 58, SpG 72, SpRY 118.

| Enzyme | 60 s | 480 s | 1920 s |
|---|---|---|---|
| SpCas9 | 1.00 / 0.28 (16) | 1.00 / 0.38 (22) | 1.00 / 0.57 (33) |
| SpG | 1.00 / 0.21 (15) | 1.00 / 0.62 (45) | 1.00 / 0.79 (57) |
| SpRY | 1.00 / 0.22 (26) | 1.00 / 0.32 (38) | 0.99 / 0.86 (103) |

Every PAM TAMIPAMI selects is a PAM HT-PAMDA calls cleaved, in 8 of 9 comparisons; in the ninth, 102 of 103. Recall is lower
at early timepoints because weakly cleaved PAMs are not yet depleted enough to be selected. With corrected rates the precision is 1.00 in all 9.

### 2. Strong-PAM recovery on disjoint reads (cross-split, original rates)

AUC / recall / precision. HT-PAMDA's own half-vs-half Jaccard on the same set is the agreement ceiling.

Half-life <= 480 s (HT-PAMDA half-vs-half Jaccard: SpCas9 0.89, SpG 0.85, SpRY 0.87):

| Enzyme | 60 s | 480 s | 1920 s |
|---|---|---|---|
| SpCas9 | 0.98 / 0.89 / 1.00 | 1.00 / 0.97 / 0.80 | 0.97 / 0.97 / 0.57 |
| SpG | 0.99 / 0.73 / 0.88 | 0.99 / 1.00 / 0.46 | 0.91 / 1.00 / 0.33 |
| SpRY | 0.98 / 0.81 / 0.80 | 0.99 / 1.00 / 0.53 | 0.89 / 0.98 / 0.20 |

Half-life <= 1920 s (HT-PAMDA half-vs-half Jaccard: SpCas9 0.96, SpG 0.93, SpRY 0.82):

| Enzyme | 60 s | 480 s | 1920 s |
|---|---|---|---|
| SpCas9 | 0.95 / 0.63 / 1.00 | 1.00 / 0.86 / 1.00 | 1.00 / 0.98 / 0.82 |
| SpG | 0.98 / 0.36 / 1.00 | 1.00 / 0.88 / 0.92 | 0.99 / 1.00 / 0.77 |
| SpRY | 0.94 / 0.43 / 0.98 | 0.99 / 0.77 / 0.95 | 0.97 / 0.99 / 0.48 |

### 3. Canonical SpCas9 PAM (NGG, 16 PAMs)

| Method | Selected | Recall | Precision |
|---|---|---|---|
| TAMIPAMI, 60 s | 16 | 1.00 | 1.00 |
| TAMIPAMI, 480 s | 22 | 1.00 | 0.73 |
| TAMIPAMI, 1920 s | 33 | 1.00 | 0.48 |
| HT-PAMDA, half-life <= 60 s | 16 | 1.00 | 1.00 |
| HT-PAMDA, half-life <= 480 s | 18 | 1.00 | 0.89 |
| HT-PAMDA, half-life <= 1920 s | 25 | 1.00 | 0.64 |

TAMIPAMI's 60 s selection is exactly the 16 NGG PAMs. Both methods recover all NGG PAMs; the later timepoints and longer
half-lives also include weaker, non-NGG PAMs (for example NAG and NGA, which are counted as misses here).
SpG and SpRY have no reference independent of HT-PAMDA.

### 4. Strong-PAM recovery on the full data (original rates)

ROC-AUC / recall / precision of TAMIPAMI's default selection. Strong-set sizes: SpCas9 18, SpG 18, SpRY 22 (half-life <= 480 s).

Half-life <= 480 s:

| Enzyme | 60 s | 480 s | 1920 s |
|---|---|---|---|
| SpCas9 | 1.00 / 0.89 / 1.00 | 1.00 / 1.00 / 0.82 | 0.97 / 1.00 / 0.55 |
| SpG | 0.99 / 0.78 / 0.93 | 1.00 / 1.00 / 0.40 | 0.93 / 1.00 / 0.32 |
| SpRY | 0.99 / 0.86 / 0.73 | 1.00 / 1.00 / 0.58 | 0.90 / 1.00 / 0.21 |

The ROC-AUC is 0.90-1.00 in all 9 comparisons. A timepoint selects PAMs of a particular strength: TAMIPAMI's selection at timepoint *t*
matches HT-PAMDA's set with half-life up to roughly 4 x *t* (half-life <= 1920 s at 480 s: precision 1.00 / 0.98 / 1.00 and recall
0.88 / 1.00 / 0.76 for SpCas9 / SpG / SpRY). The strict set (half-life <= 60 s: SpCas9 16 PAMs, SpG 5, SpRY none) is recalled
completely at every timepoint, with more other PAMs selected at later timepoints.
Tables for half-life <= 1920 s and <= 60 s, and for corrected rates, are in `results/SUMMARY.md`;
`results/strong_cleavage_curve.png` shows recall and precision across a continuous range of rate thresholds.

## Reproducing

Each step reads what the previous one wrote. Environments:
- **TAMIPAMI environment** (`tamipami-benchmark`, from `../../environment.yml`): TAMIPAMI v0.5.0 with its default selection
  (BH, minimum depletion 0.10, detection limit 50 expected reads). Install it as described in the top-level readme.
- **HT-PAMDA environment** (`htpamdaenv`): from the HT-PAMDA fork's `environment.yml` (Python 3.8, numpy 1.18.1, pandas 1.0.3,
  scipy 1.4.1), only for step 2. scipy 1.4.1 does not load against current conda `libcxx`;
  `conda install -n htpamdaenv libcxx=14` fixes this (an environment pin, not a code change).
- **HT-PAMDA clone**: `export HTPAMDA_REPO=/path/to/HT-PAMDA` (a clone of github.com/USDA-ARS-GBRU/HT-PAMDA with local
  branches `master` and `proposed-fixes`), which holds the raw example FASTQs. See [`../readme.md`](../readme.md).

```bash
# Run from this folder (htpamda/tamipami_comparison).
# 0. Demultiplex per lane (once; needs Rust). ht_demux's default behavior is unchanged; --per-lane keeps lanes separate.
(cd ../demux && cargo build --release)
../demux/target/release/fastq_barcode_splitter -i $HTPAMDA_REPO/fastqs -o ../data/example_demux_by_lane --per-lane

# 1. k-mer counts per sample, lane and spacer                                           [tamipami-benchmark]
python 01_count_kmers.py
# 2. unmodified HT-PAMDA on lane subsets (A = lanes 1,3; B = lanes 2,4; ALL = validation) [htpamdaenv]
bash 02_run_htpamda_lane_splits.sh
# 3. selection precision and recovery of the HT-PAMDA cleaved set                       [tamipami-benchmark]
python 03_set_recovery.py
# 4. strong-PAM recovery, cross-split, canonical NGG check                              [tamipami-benchmark]
python 04_strong_cleavage.py
# 5. validation: both demultiplexing routes assign the same reads
python 05_check_read_assignment.py
# 6. generate results/SUMMARY.md from the CSVs (run last)
python 06_summary_tables.py
# 7. depth downsampling
python 07_depth_downsampling.py
```

Each step takes seconds to a few minutes. Everything with a random element (bootstrap, TAMIPAMI's Dirichlet sampling) is seeded,
so reruns are identical.

## Data and what was validated

- **Reads.** Single-end 65 nt forward reads from `example_PAMDA_data` and `example_PAM_library` in the HT-PAMDA fork's `fastqs/`. The 10 nt
  reverse reads carry only a barcode and do not overlap, so TAMIPAMI runs in single-end mode (no `bbmerge`). Both
  HT-PAMDA spacers are counted (3prime orientation) and summed.
- **Timepoints.** Pools 10, 11, 12 = 60, 480, 1920 s (HT-PAMDA `TIMEPOINTS = [0, 60, 480, 1920]` in `inputs.py`).
- **Demultiplexing.** `../demux` (Rust). Its default output is byte-identical to the committed
  `../data/example_demux_out`. The `--per-lane` flag only changes which file a read is written to; per-lane files sum
  to the pooled counts.
- **Same reads in both methods.** HT-PAMDA's own raw counts equal the reads TAMIPAMI counted for 8 of 9 samples and differ
  by one read in the ninth (1,393,534 reads in total): `results/read_assignment_check.csv`.
- **HT-PAMDA lane runs use the real pipeline.** `htpamda_lane_driver.py` imports the unmodified `master` code and takes every
  parameter from HT-PAMDA's own `inputs.py` / `library_QC_inputs.py`; it overrides only where the reads are. Run on all
  four lanes it reproduces `rates_original.csv` exactly (`results/htpamda_lane_halves/provenance.txt`).

## Limitations

- The example data are a truncated subset of the published run (about 130,000-170,000 reads per timed sample).
- Both methods use the same libraries, reactions and sequencing run, so agreement tests the analysis methods, not
  experimental reproducibility. Lanes are technical replicates.
- The strong sets are small (5-50 PAMs); SpRY has no PAM with half-life <= 60 s and SpG has 5.
- The strong and cleaved sets are defined by HT-PAMDA, so most comparisons measure agreement with HT-PAMDA, not accuracy.
  Only SpCas9 has an independent reference (NGG).
- Analysis 1 uses the same reads in both methods; analysis 2 does not.
- TAMIPAMI's z-scores saturate for the strongest PAMs; the analyses here concern which PAMs are selected, not their order.
- HT-PAMDA's time unit is assumed to be seconds (the 60/480/1920 s labels and the half-lives depend on it).
- Only 4-nt PAMs in the 3prime orientation are compared. SpG is identified from the barcode file.

## Files

| File | Purpose |
|---|---|
| `kt_lib.py` | All constants (design, thresholds, bootstrap settings) and shared helpers |
| `01_count_kmers.py` | k-mer counts per sample, lane and spacer, from `fastqs/example_demux_by_lane` |
| `htpamda_lane_driver.py`, `02_run_htpamda_lane_splits.sh` | Unmodified HT-PAMDA on lane subsets, with validation |
| `03_set_recovery.py` | Selection precision and recovery of the HT-PAMDA cleaved set |
| `04_strong_cleavage.py` | Half-life sweep, cross-split strong sets, canonical SpCas9 PAM check |
| `05_check_read_assignment.py` | Checks that both demultiplexing routes assign the same reads |
| `06_summary_tables.py` | Generates `results/SUMMARY.md` |
| `results/*.csv` | `set_recovery`, `strong_cleavage_halflife`, `strong_cleavage_cross_split`, `strong_cleavage_curve`, `canonical_pam_spcas9`, `read_assignment_check` |
| `results/counts/counts_by_lane.json` | Cached 4-mer counts (every full-depth design is a sum of these) |
| `results/htpamda_lane_halves/` | HT-PAMDA rate tables for lanes A, B and ALL, plus `provenance.txt` |
