# Hauck-Donner fix and selection rule

Benchmarks behind the v0.5.0 statistical changes.

- `ablation_null_se.py` runs two versions of `tamipami/pam.py` on the same inputs: the last release before the fix
  (default `09a686b`, from the tamipami git history) and the working tree, which uses the standard error under the null.
  It reports Xiang recall and null calls, HT-PAMDA precision, recall and AUC, and the control-vs-control null. Its calls are
  plain BH (q <= 0.05) and the automatic cutoff, because the older code has no default selection.
- `selection_prototype.py` compares selection rules on the same tables (z only, a minimum depletion delta, a detection
  limit `min_exp`, and combinations). `min_exp=50, delta=0.10` is the v0.5.0 default.

```bash
export TAMIPAMI_REPO=/path/to/tamipami      # default: ../tamipami next to this repository
python ablation_null_se/ablation_null_se.py --jobs 3
python ablation_null_se/selection_prototype.py
```

Output files and reports label the Xiang screen `zhang` / "Zhang".

## Results (original = `09a686b`, null_se = v0.5.0)

| | original | null_se |
|---|---|---|
| Xiang: published TAM called, plain BH (of 28) | 27 | 28 |
| Xiang: ISEfa4 TTTAA z-score | 2.7 | 98.2 |
| Xiang: calls per active run at its TAM length, median | 3 | 4 |
| Xiang no-signal runs with a call, k = 4 / k = 5 (of 36) | 1 / 0 | 2 / 12 |
| Xiang no-signal calls in total, k = 4 / k = 5 | 1 / 0 | 2 / 80 |
| HT-PAMDA: mean AUC against the cleaved set | 0.946 | 0.947 |
| HT-PAMDA: mean AUC against the strong set (480 s) | 0.975 | 0.997 |
| HT-PAMDA: plain BH precision / recall | 0.798 / 0.787 | 0.800 / 0.789 |
| HT-PAMDA: automatic cutoff, selections / precision / recall | 355 / 0.997 / 0.473 | 153 / 1.000 / 0.221 |
| HT-PAMDA control vs. control: plain BH calls | 0 | 0 |

The fix recovers the strongly depleted TAM that the old standard error hid (ISEfa4). Under plain BH it also produces more
calls in the shallow 5-mer runs without signal; the v0.5.0 default selection reduces these from 80 calls in 12 runs to 3
calls in 1 run ([`../xiang_tnpb/`](../xiang_tnpb/readme.md)). Full numbers: [`results/report.txt`](results/report.txt).

They need the Xiang counts (`xiang_tnpb/results/counts`) and the HT-PAMDA counts
(`htpamda/tamipami_comparison/results/counts`), both committed. Results are in `results/` and `results_prototype/`.
