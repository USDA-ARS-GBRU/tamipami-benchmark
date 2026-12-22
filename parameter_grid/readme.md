# Parameter grid and held-out analysis (Supplementary Table S7)

Responds to Reviewer 1, comment 3 ("thresholds could be tuned toward the expected answer"). It applies TAMIPAMI v0.5.0's
selection with 75 combinations of its three parameters to the benchmark datasets.

**The default parameters were chosen during development on these same datasets. This is a robustness and sensitivity
analysis, not an independent test.** Leaving a family out here does not undo that.

## Run

```bash
python parameter_grid/01_cache_and_check.py --jobs 8   # run the sampler once per dataset, check reproduction
python parameter_grid/02_grid_and_report.py            # grid, summaries, held-out analysis, figure, report
```

Only committed counts are read (no FASTQ). The sampler uses the package's fixed seed and the simulated nulls use the
random stream of `null_control/run_null_control.py`. The first script stops with an error unless the grid's selection
function reproduces the package's own selection and the committed results (`reproduction_check.txt`).

## Design

- **Grid.** `min_depletion` 0, 0.05, **0.10**, 0.20, 0.30; `min_expected` 10, 25, **50**, 100, 200; `q` 0.01, **0.05**,
  0.10 (defaults in bold). The 50% cap is kept. The selection is the package's `pam.select_kmers`, which recomputes
  Benjamini-Hochberg over the k-mers tested at each point; the sampler outputs do not depend on the three parameters.
- **Own enzymes** (7 experiments of 6 enzymes; SpCas9 twice, both with RTW554 control 1), k = published motif length.
  AsCas12a truth is TTTV, GTTV and GCTV; TTTV alone is also recorded.
- **HT-PAMDA** (WT SpCas9, SpG, SpRY at 60, 480, 1920 s), k = 4; truth is the cleaved set from the original rates.
- **Xiang screen**: 28 active systems (recall at the length of the published TAM, one k-mer each) and 36 no-signal
  systems at k = 3, 4, 5. The 14 de novo systems are excluded.
- **Null controls**: the 6 directed RTW574 control pairs, and 500 simulated replicates at each of two depths
  (171,537 / 130,279 and 20,000 / 10,000 reads), all at k = 3, 4, 5.
- A **test** is one run at one k. The false-call rate is the share of tests with any call.
- **Mean recall** is the mean over the 44 truth sets (7 + 9 + 28), so Xiang carries the most weight.

## Held-out rule (fixed before the grid was run)

Leave out one of the four families. Among grid points with zero false calls in the null and no-signal data of the other
three, take the one with the highest mean recall over their truth sets; ties go to the point closest to the defaults
(L1 distance on rank-scaled parameters), then to the more conservative point. Averaging the three family means instead
of the individual truth sets is reported as a sensitivity check (`family_weighted` in `held_out.csv`).

## Results

At the defaults: Xiang 28/28, HT-PAMDA mean precision 0.976, own-enzyme recall 1.000. The defaults are **not** free of
false calls: 3 calls in 1 of 108 no-signal tests (IS606, k = 5) and 2 calls in 2 of 3,018 null tests (both low-depth
simulation, k = 3).

| Held-out family | Chosen on the other three | Chosen point on held-out family | Defaults on held-out family |
|---|---|---|---|
| Own enzymes | 0.20, 50, 0.05 | recall 0.984 | recall 1.000 |
| HT-PAMDA | 0.20, 50, 0.05 | recall 0.611, precision 0.987 | recall 0.692, precision 0.976 |
| Xiang | 0.20, 50, 0.05 | 28/28, 0 no-signal calls | 28/28, 3 no-signal calls |
| Null controls | 0.20, 50, 0.05 | 0 calls | 2 calls |

Both ways of averaging recall choose the same point. It is stricter than the default in `min_depletion`: it removes the
few false calls and loses recall, mostly on HT-PAMDA. See `results/report.txt` for ranges and the effect
of each parameter.

## Outputs (`results/`)

Column names and family labels in these files call the Xiang screen `zhang`.

| File | Content |
|---|---|
| `summary_table.csv` | Supplementary Table S7: defaults, one parameter changed at a time, best and worst points, range |
| `family_summary.csv` | All 75 grid points, summarized by family |
| `grid_results.csv` | Every grid point, dataset and k (simulated replicates aggregated per depth and k) |
| `held_out.csv` | Leave-one-family-out results |
| `parameter_grid_heatmaps.png`, `.pdf` | Mean recall and false-call rates over `min_depletion` x `min_expected`, for each q |
| `report.txt` | Headline numbers, tamipami and repository commits |
| `reproduction_check.txt` | Reproduction check |
| `cache/` | Cached k-mer tables. The simulated-null caches (about 36 MB) are git-ignored and rebuilt by the first script |
