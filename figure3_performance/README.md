# Figure 3: how well the default selection performs

Draws the performance figure of the paper from the result files of the other benchmarks. Nothing is recomputed here, so
rerun those analyses first if their inputs change.

| Panel | What it shows | Read from |
|---|---|---|
| a, b | HT-PAMDA concordance for SpCas9, SpG and SpRY at the three timepoints: ROC-AUC of the z-scores against the cleaved set (a), and precision and recall of the default selection (b) | [`htpamda/tamipami_comparison/results/set_recovery.csv`](../htpamda/readme.md) |
| c | Xiang et al. TnpB/IS200/IS605 screen: published TAM called in the 28 systems that have one (each scored at the length of its own TAM), and runs with a call among the 36 same-library no-signal runs; default selection vs plain BH | [`xiang_tnpb/results/summary.csv`](../xiang_tnpb/readme.md) |
| d | Negative controls: k-mers called when a control library is treated as the cut library (six directed pairs of the three RTW574 libraries) | [`null_control/results/null_real_lab_controls.csv`](../null_control/README.md) |
| e, f | Detection limit: recall and precision of the default selection against the published motif as the experimental library is subsampled | [`downsampling/results/downsampling_summary.csv`](../downsampling/README.md) |

```bash
python figure3_performance/make_figure3.py     # from the repository root
```

Outputs in `results/`: `figure3_performance.{png,pdf,svg}`, `figure3_panel_c_counts.csv` (the counts plotted in panel c) and
`provenance/make_figure3.json` (TAMIPAMI version and commit of the checkout that was imported; the figure itself only reads
files). "Default selection" is TAMIPAMI's default call (see the [top-level readme](../readme.md#conventions)).
