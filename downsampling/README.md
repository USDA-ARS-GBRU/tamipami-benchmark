# Read-depth downsampling

Responds to Reviewer 1, comment 6 (detection limit). Uses the lab's own experiments (`data/metadata/experiments.csv`, FASTQ in
`data/fastq`): SpCas9 (NGG, experiments 1 and 2; both use RTW554 control 1 because RTW554 control 2 is potentially contaminated and is not used as a control), AsCas12a and LbCas12a (TTTV / TTN), BrCas12b and Cas12i1 (TTN) and AmaTnpB (TTCAC).
No HT-PAMDA data is involved.

Results are for TAMIPAMI v0.5.0.

## Design

- Full-depth control and experimental 5-mer counts are made once (bbmerge, as in the TAMIPAMI workflow) and cached in
  `results/counts_5mer.json`.
- Depths are target numbers of experimental reads per k-mer, the same for every enzyme: 20,000, 10,000, 5,000, 1,000, 800, 500, 300, 200, 150, 100, 75, 50, 35 and 20. Each target is turned into a thinning fraction for each experiment (target / its full-depth reads per k-mer), and targets above an experiment's own depth are skipped. Both libraries are thinned by independent binomial draws, which is equivalent to keeping each read with that probability. The unthinned run is the reference. TAMIPAMI is rerun and its calls at k = the motif
  length are scored.
- Metrics that need no cutoff: AUC (do motif k-mers have higher z-scores than other k-mers?) and top-n recall. The calls scored
  are TAMIPAMI's default selection (primary: depleted by more than 0.10 at BH q <= 0.05, 50-read detection limit) and, for
  comparison, plain BH (q <= 0.05). The automatic cutoff is kept in the CSV files; it is a two-group split, not a significance
  test, and is unstable at the depths tested.
- Truth is the published motif in `experiments.csv`; recall = share of motif k-mers selected, precision = share of selected k-mers
  that match the motif. Jaccard against TAMIPAMI's own full-depth selection is also reported, because some motifs
  (for example TTN) are loose descriptions of the real preference.
- Depth is reported as experimental reads and as reads per k-mer (reads / 4^k). AmaTnpB, the shallowest experiment, has
  130,279 experimental read pairs, about 127 per 5-mer.

## Results

Recall of the published motif by the default selection (plain BH in parentheses), mean over 50 thinnings. Full table:
[`results/SUMMARY.md`](results/SUMMARY.md).

| Experiment | full depth | 200 reads per k-mer | 100 | 75 | 50 | 35 |
|---|---|---|---|---|---|---|
| SpCas9 (exp 1) | 1.00 (1.00) | 1.00 (1.00) | 1.00 (1.00) | 0.96 (1.00) | 0.17 (1.00) | 0.00 (0.96) |
| SpCas9 (exp 2) | 1.00 (1.00) | 1.00 (1.00) | 0.83 (0.98) | 0.26 (0.93) | 0.00 (0.76) | 0.00 (0.59) |
| BrCas12b | 1.00 (1.00) | 1.00 (1.00) | 0.99 (1.00) | 0.81 (1.00) | 0.14 (1.00) | 0.01 (1.00) |
| Cas12i1 | 1.00 (1.00) | 0.89 (0.94) | 0.73 (0.84) | 0.32 (0.74) | 0.01 (0.65) | 0.00 (0.57) |
| LbCas12a | 1.00 (1.00) | 0.94 (0.98) | 0.14 (0.94) | 0.00 (0.88) | 0.00 (0.83) | 0.00 (0.76) |
| AsCas12a | 1.00 (1.00) | 0.34 (0.75) | 0.00 (0.61) | 0.00 (0.58) | 0.00 (0.46) | 0.00 (0.39) |
| AmaTnpB (114 at full depth) | 1.00 (1.00) | - | 0.72 (0.98) | 0.48 (0.74) | 0.18 (0.24) | 0.00 (0.06) |

- The ranking survives thinning much better than the calls: at 50 reads per k-mer the mean AUC is still 0.96-1.00 for every
  experiment except AsCas12a (0.91), while the default selection recovers at most 18% of any motif.
- The default selection tests only k-mers above its 50-read detection limit, so it calls almost nothing at 35 reads per k-mer
  or fewer. How many reads per k-mer it needs depends on the strength of cutting: about 75-100 for SpCas9 experiment 1 and
  BrCas12b, 100-150 for SpCas9 experiment 2, 150-200 for Cas12i1 and LbCas12a, and several hundred for AsCas12a.
- Plain BH keeps more recall at low depth. It has no detection limit, and its false-positive rate for 5-mers is not
  controlled at about 10 reads per k-mer (see [`../null_control/`](../null_control/README.md)).
- Precision against the published motif is low at full depth for AsCas12a (0.18), LbCas12a (0.16), BrCas12b (0.36) and Cas12i1
  (0.50): more k-mers are depleted than the published motif lists. For SpCas9 experiment 2 it is 0.67 (default, 6 calls: the
  four NGG plus GAG and AAG). Precision here measures agreement with the motif as written, not a false-positive rate.

## Run

```bash
python downsampling/run_downsampling.py [--reps 50] [--jobs 4]
```

Counting the FASTQ takes a few minutes (each pair is merged once). The downsampling itself is fast. Seeds are fixed.
Outputs: `results/downsampling_runs.csv` (one row per run), `downsampling_summary.csv`, `SUMMARY.md`, `downsampling.png` (main figure: one panel per experiment, AUC and the recall of the default selection and of plain BH against
depth, with total reads on the top axis) and
`downsampling_curves.png` (supplement: ROC and precision-recall curves per enzyme, one line per depth).
