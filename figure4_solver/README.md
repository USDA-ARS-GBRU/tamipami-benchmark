# Figure 4: the degenerate-sequence solver

Draws the solver figure of the paper from the existing solver benchmarks. Nothing is recomputed here.

| Panel | What it shows | Read from |
|---|---|---|
| a | Agreement with an independent exact oracle: sets tested, sets for which the oracle proved the optimum, and sets for which TAMIPAMI's answer equals the proven optimum | `degenerate_solver/results/oracle_summary.csv` and `oracle_*.jsonl` |
| b | TAMIPAMI solve time against input size (number of k-mers), by k | `degenerate_solver/results/oracle_*.jsonl` |
| c | Planted-pattern check: the solver's codes against the planted degenerate set (equivalent, better, valid-different, worse, invalid). This is not an accuracy test; "better" and "valid-different" are not errors | `degenerate_multi/*/summary.csv` |

Panel a: the bars are nested (all sets tested, optimum proven by the oracle, TAMIPAMI equals the proven optimum). Light grey
beyond the darker bars marks sets where the oracle did not prove the optimum within 300 s per level (11 of 2,365, all dense:
random k=4 sets and the SpCas9 top 50%). TAMIPAMI is not scored on them. Where the oracle did prove the optimum, TAMIPAMI
matched it every time. See [`degenerate_solver/README.md`](../degenerate_solver/README.md) and
[`degenerate_multi/README.md`](../degenerate_multi/README.md).

```bash
python figure4_solver/make_figure4.py     # from the repository root
```

Outputs in `results/`: `figure4_solver.{png,pdf,svg}` and `provenance/make_figure4.json`.
