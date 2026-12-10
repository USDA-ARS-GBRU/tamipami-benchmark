# Xiang et al. TnpB TAM screen

Benchmark of TAMIPAMI on the published TnpB/IS200/IS605 TAM screen (Xiang et al.,
[PRJNA937454](https://www.ncbi.nlm.nih.gov/bioproject/937454), *Nature Biotechnology*, [doi](https://doi.org/10.1038/s41587-023-01857-x); 79 runs): an E. coli plasmid
interference assay with a 5' N5 TAM library and one shared control, `TAM_NC` (SRR23592606).

- 28 systems with a TAM reported in the paper (`active_28`), 36 with none (`no_signal_36`, used as same-library
  negatives) and 14 without one in the paper (`denovo_14`). `runs.tsv` lists every run; `truth_tams.tsv` the 28 TAMs.
- The selection is TAMIPAMI's default (depleted by more than 0.10 at BH q <= 0.05, 50-read detection limit). Plain BH
  (q <= 0.05) and the old automatic cutoff are reported for comparison. `results/` holds the per-run k-mer tables,
  calibration and `report.txt`.

## Results (TAMIPAMI v0.5.0)

| | Default selection | Plain BH |
|---|---|---|
| Published TAM called, at its own length (of 28) | 28 | 28 |
| No-signal runs with any call, k = 3 / 4 / 5 (of 36) | 0 / 0 / 1 | 0 / 2 / 12 |
| Calls in the no-signal runs, k = 3 / 4 / 5 | 0 / 0 / 3 | 0 / 2 / 80 |
| Systems without a published TAM with a call, k = 4 / 5 (of 14) | 10 / 10 | 10 / 12 |

For all 28 systems the degenerate sequences of the default selection cover the published TAM, and the top-ranked k-mer
carries it in 24. The one no-signal run with a call is IS606 (3 5-mers, about 85 experimental reads per k-mer).

## Getting the exact files

```bash
bash xiang_tnpb/download.sh      # SRR23592528..SRR23592606 with prefetch + fasterq-dump, into xiang_tnpb/tnpb_tam/ (about 2.4 GB)
```

Not committed (see `.gitignore`): the FASTQs (`tnpb_tam/`), the SRA prefetch folders (`SRR*/`) and the publisher's
paper and supplements (`docs/`, from <https://doi.org/10.1038/s41587-023-01857-x>; the supplementary tables give the
TAM for each system).

## Running

```bash
python xiang_tnpb/run_zhang_tamipami.py --jobs 3                 # all 79 runs, writes results/
python xiang_tnpb/run_zhang_tamipami.py --plot-only              # redraw the figures from results/
python xiang_tnpb/run_zhang_tamipami.py --control pooled --out xiang_tnpb/results_pooled
```

`TAMIPAMI_REPO=/path/to/tamipami` runs a checkout instead of the installed package.
`TAM_NC` has its own bottleneck and is depleted at TTAC/TTTAC in all 36 negatives, which affects the TTAC enzymes
(ISBce3, ISCbt1, ISClte2, ISNsp2, ISNsp3; all five are still called, ranked first); `--control pooled` is the sensitivity
analysis for this (its results are not committed). The default selection only tests k-mers
with at least 50 expected experimental reads, so shallow runs can call nothing at k = 5 (`reads_per_5mer` in `runs.tsv`).
