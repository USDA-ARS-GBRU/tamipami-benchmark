# Hauck-Donner fix and selection rule

Benchmarks behind the v0.5.0 statistical changes.

- `ablation_null_se.py` runs two versions of `tamipami/pam.py` on the same inputs: the last release before the fix
  (default `09a686b`, from the tamipami git history) and the working tree, which uses the standard error under the null.
  It reports Zhang recall and null calls, HT-PAMDA precision, recall and AUC, and the control-vs-control null.
- `selection_prototype.py` compares selection rules on the same tables (z only, a minimum depletion delta, a detection
  limit `min_exp`, and combinations). `min_exp=50, delta=0.10` is the v0.5.0 default.

```bash
export TAMIPAMI_REPO=/path/to/tamipami      # default: ../tamipami next to this repository
python ablation_null_se/ablation_null_se.py --jobs 3
python ablation_null_se/selection_prototype.py
```

They need the Zhang counts (`zhang_tnpb/results/counts`) and the HT-PAMDA counts
(`htpamda/tamipami_comparison/results/counts`), both committed. Results are in `results/` and `results_prototype/`.
