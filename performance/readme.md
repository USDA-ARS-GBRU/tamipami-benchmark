# Benchmarking performance of TamiPami

Nothing here hard codes a version. Each benchmark target is a git *ref*: by default the most recent
release tag and the current working tree. Result files are named from `git describe`
(for example `results/cli_v0.3.4.csv`) and each has a `.meta.json` sidecar recording the commit, tags,
whether the working tree was dirty, the hardware, and Chrome/BBMap/Python versions. Tagged refs are
checked out into a temporary `git worktree` and imported through `PYTHONPATH`, so nothing is installed
and your checkout is untouched.

The tamipami checkout being benchmarked is `../../tamipami` (next to this repository) unless `TAMIPAMI_REPO` is set;
it needs its git history and release tags.

Use the conda environment from `../environment.yml` (it provides `bbmerge.sh`, `psutil` and `selenium`). The web app
benchmark also needs Google Chrome. **Run the commands below from this folder (`performance/`)**, on an otherwise idle
machine.
For publishable numbers, commit first: working-tree results are labeled `-dirty` and are only
reproducible if the exact diff is kept.

## Current results: v0.4.1 and v0.5.0

Median of 5 runs, measured on 3 December 2026 (full tables with means, SDs, memory and CPU are below).

| Experiment | Enzyme | CLI `process` (s), v0.4.1 / v0.5.0 | CLI `predict` (s), v0.4.1 / v0.5.0 | Web app (s), v0.4.1 / v0.5.0 |
|---|---|---|---|---|
| 1 | SpCas9 | 13.0 / 13.5 | 4.2 / 4.4 | 10.2 / 10.3 |
| 2 | SpCas9 | 14.9 / 15.2 | 7.3 / 7.4 | 12.2 / 12.2 |
| 3 | AmaTnpB | 6.3 / 7.2 | 2.5 / 2.8 | 3.5 / 3.6 |
| 4 | AsCas12a | 24.8 / 25.3 | 12.8 / 12.9 | 22.2 / 22.5 |
| 5 | BrCas12b | 13.4 / 13.8 | 6.1 / 6.2 | 10.7 / 10.9 |
| 6 | Cas12i1 | 26.4 / 26.7 | 9.6 / 9.7 | 23.8 / 23.6 |
| 7 | LbCas12a | 19.1 / 19.4 | 12.8 / 12.9 | 16.2 / 16.2 |

- The two releases take about the same time and peak memory. v0.5.0's median times are within 6% of v0.4.1's, except for
  AmaTnpB, the shortest runs (CLI `process` 14% and `predict` 9% higher, under 1 s each). Median peak memory is within 4%.
- **Occasional stalls.** A few runs include several idle seconds (average CPU falls while the others stay flat), which inflates the
  mean and SD of that cell, for example CLI `predict` for experiment 1 under v0.4.1. Medians are not affected. An earlier pass
  of the web app benchmark had such stalls in consecutive runs and of 5 or 10 s each; it was discarded and the whole web app
  benchmark and the v0.4.1 CLI benchmark were rerun. The cause was not identified. Check the per-run CSV files before quoting a
  mean.
- **Compare versions within one session only.** An earlier v0.4.1 run (20 November 2026, in the git history) on the same Mac was
  faster than today's v0.4.1 run (web app, experiment 1: 6.8 vs 10.2 s) and used more memory in `process`. In a spot check on
  one experiment the previous and the new conda environment gave nearly the same CLI times, so the environment does not
  explain the CLI difference; the likely cause is the state of the machine, which was not confirmed.

## Command line benchmarking

```bash
python run_benchmark.py --ref v0.4.1 --ref v0.5.0 --num_runs 5  # any tags, branches or commits
python run_benchmark.py --num_runs 5                      # default: latest tag + working tree
```

Runs `process` then `predict` for every row of `../data/metadata/experiments.csv` (FASTQ in `../data/fastq`)
and reports wall time, peak memory and average CPU of the whole process tree (including the `bbmerge.sh`
Java child). `predict` uses a fixed z-score cutoff of 2 for every k-mer length stored in the HDF5 file, so
the workload is identical across releases. CPU is total CPU time over wall time (100% = one core busy).

## Web application benchmarking

```bash
python benchmark_app_chrome.py --ref v0.4.1 --ref v0.5.0 --num-runs 5 --headless  # same --ref options
```

For each ref the script starts its own `tamipami serve` on a free port and drives the real UI with
[Selenium](https://www.selenium.dev/documentation/), recording elapsed time and the server-side and browser-side
memory and CPU. The app does not cache FASTQ processing, so every submission is a first run.

## Summaries and figures

```bash
python summarize_benchmarks.py
```

Rebuilds the tables and PNG figures in `results/` from whatever result files exist and rewrites the
block below. For publication-style ggplot2 figures (PNG and PDF) and styled HTML tables in `results/R/`, run
`Rscript summarize_benchmarks.R` (needs R with ggplot2, dplyr, tidyr, readr, patchwork, kableExtra, jsonlite and scales).

Results in `results/archive/` are not summarized: they come from an uncommitted pre-v0.4.0 working tree, so they cannot be
reproduced, and SpCas9 experiment 2 then used a different control library. Degenerate-sequence solver benchmarks are in
[`../degenerate_solver/`](../degenerate_solver/README.md) and [`../degenerate_multi/`](../degenerate_multi/README.md).

<!-- BEGIN AUTO -->
## Test system configuration

Retrieved automatically when the benchmarks ran.

| Attribute | Value |
|---|---|
| Model | MacBook Pro |
| Chip | Apple M5 Pro |
| Cores | 15 (5 Super and 10 Performance) |
| Memory | 24 GB |
| macOS | 26.7.3 |
| Browser | Google Chrome 158.0.8127.108 |
| Python | 3.13.18 |

## Results

Generated by `summarize_benchmarks.py`; a styled version is in `results/report.html`.

### CLI results

#### v0.4.1

Commit `09a686b7e`, run 2026-12-04; mean ± SD.

| Experiment | Enzyme | Runs | Process time (s) | Predict time (s) | Process peak memory (MB) | Predict peak memory (MB) | Process avg CPU (%) | Predict avg CPU (%) | Control read pairs | Experimental read pairs |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | SpyCas9 | 5 | 13.1 ± 0.1 | 5.8 ± 3.8 | 1685 ± 3 | 391 ± 2 | 1036.1 ± 12.3 | 115.6 ± 35.4 | 642,368 | 551,539 |
| 2 | SpyCas9 | 5 | 15.0 ± 0.1 | 7.3 ± 0.1 | 1688 ± 7 | 641 ± 9 | 1103.1 ± 6.2 | 253.1 ± 1.5 | 642,368 | 827,259 |
| 3 | AmaTnpB | 5 | 6.3 ± 0.1 | 2.7 ± 0.4 | 1600 ± 7 | 316 ± 2 | 600.8 ± 12.6 | 78.1 ± 9.6 | 171,537 | 130,279 |
| 4 | AsCas12a | 5 | 24.8 ± 0.1 | 12.8 ± 0.1 | 1682 ± 6 | 1015 ± 17 | 1246.4 ± 2.8 | 328.7 ± 1.1 | 642,982 | 2,247,820 |
| 5 | BrCas12b | 5 | 13.4 ± 0.0 | 6.1 ± 0.0 | 1691 ± 6 | 444 ± 3 | 1068.8 ± 3.9 | 192.0 ± 0.7 | 642,982 | 686,819 |
| 6 | Cas12i1 | 5 | 26.4 ± 0.2 | 9.6 ± 0.0 | 1700 ± 10 | 763 ± 31 | 1266.0 ± 4.9 | 266.9 ± 1.3 | 1,278,593 | 1,686,551 |
| 7 | LbCas12a | 5 | 19.1 ± 0.2 | 12.8 ± 0.1 | 1682 ± 4 | 1289 ± 20 | 1178.7 ± 6.8 | 314.7 ± 1.5 | 642,982 | 1,436,737 |

#### v0.5.0

Commit `080ce74d6`, run 2026-12-03; mean ± SD.

| Experiment | Enzyme | Runs | Process time (s) | Predict time (s) | Process peak memory (MB) | Predict peak memory (MB) | Process avg CPU (%) | Predict avg CPU (%) | Control read pairs | Experimental read pairs |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | SpyCas9 | 5 | 13.4 ± 0.2 | 4.4 ± 0.1 | 1681 ± 3 | 394 ± 1 | 1020.8 ± 13.1 | 129.8 ± 2.6 | 642,368 | 551,539 |
| 2 | SpyCas9 | 5 | 15.2 ± 0.2 | 7.4 ± 0.1 | 1693 ± 13 | 656 ± 12 | 1080.7 ± 5.6 | 252.0 ± 1.2 | 642,368 | 827,259 |
| 3 | AmaTnpB | 5 | 7.4 ± 0.9 | 3.0 ± 0.6 | 1586 ± 36 | 317 ± 1 | 523.9 ± 60.0 | 76.4 ± 11.4 | 171,537 | 130,279 |
| 4 | AsCas12a | 5 | 25.3 ± 0.1 | 13.0 ± 0.2 | 1686 ± 7 | 1000 ± 21 | 1227.2 ± 2.9 | 330.0 ± 3.3 | 642,982 | 2,247,820 |
| 5 | BrCas12b | 5 | 13.9 ± 0.2 | 6.3 ± 0.2 | 1680 ± 9 | 444 ± 2 | 1040.9 ± 9.1 | 190.3 ± 2.7 | 642,982 | 686,819 |
| 6 | Cas12i1 | 5 | 26.7 ± 0.1 | 9.7 ± 0.1 | 1701 ± 13 | 751 ± 13 | 1255.5 ± 10.8 | 268.6 ± 2.4 | 1,278,593 | 1,686,551 |
| 7 | LbCas12a | 5 | 20.3 ± 1.7 | 13.7 ± 2.2 | 1690 ± 8 | 1282 ± 12 | 1110.1 ± 83.0 | 299.6 ± 37.3 | 642,982 | 1,436,737 |

![Command line benchmark](results/cli_benchmark.png)

### Web application results

#### v0.4.1

Commit `09a686b7e`, run 2026-12-04; mean ± SD.

| Experiment | Enzyme | Runs | Elapsed time (s) | Server peak memory (MB) | Server avg CPU (%) | Browser peak memory (MB) | Browser avg CPU (%) | Control read pairs | Experimental read pairs |
|---|---|---|---|---|---|---|---|---|---|
| 1 | SpyCas9 | 5 | 10.2 ± 0.1 | 1485 ± 5 | 1293.0 ± 5.6 | 1262 ± 66 | 9.2 ± 1.8 | 642,368 | 551,539 |
| 2 | SpyCas9 | 5 | 12.2 ± 0.1 | 1505 ± 6 | 1315.7 ± 5.9 | 1388 ± 20 | 8.4 ± 2.6 | 642,368 | 827,259 |
| 3 | AmaTnpB | 5 | 3.5 ± 0.0 | 1134 ± 3 | 978.5 ± 23.9 | 1026 ± 109 | 13.2 ± 6.8 | 171,537 | 130,279 |
| 4 | AsCas12a | 5 | 22.3 ± 0.4 | 1868 ± 4 | 1374.1 ± 7.1 | 1415 ± 29 | 6.2 ± 1.2 | 642,982 | 2,247,820 |
| 5 | BrCas12b | 5 | 10.7 ± 0.1 | 1450 ± 6 | 1301.0 ± 3.9 | 1454 ± 39 | 8.4 ± 2.6 | 642,982 | 686,819 |
| 6 | Cas12i1 | 5 | 23.7 ± 0.2 | 1923 ± 9 | 1382.2 ± 7.9 | 1506 ± 39 | 7.8 ± 0.8 | 1,278,593 | 1,686,551 |
| 7 | LbCas12a | 5 | 16.3 ± 0.1 | 1661 ± 11 | 1348.9 ± 3.1 | 1590 ± 28 | 6.9 ± 2.2 | 642,982 | 1,436,737 |

#### v0.5.0

Commit `080ce74d6`, run 2026-12-04; mean ± SD.

| Experiment | Enzyme | Runs | Elapsed time (s) | Server peak memory (MB) | Server avg CPU (%) | Browser peak memory (MB) | Browser avg CPU (%) | Control read pairs | Experimental read pairs |
|---|---|---|---|---|---|---|---|---|---|
| 1 | SpyCas9 | 5 | 10.3 ± 0.1 | 1484 ± 6 | 1276.0 ± 10.5 | 1279 ± 90 | 10.5 ± 2.8 | 642,368 | 551,539 |
| 2 | SpyCas9 | 5 | 12.1 ± 0.1 | 1514 ± 9 | 1305.6 ± 4.8 | 1365 ± 28 | 6.8 ± 2.6 | 642,368 | 827,259 |
| 3 | AmaTnpB | 5 | 3.6 ± 0.1 | 1130 ± 8 | 940.4 ± 20.9 | 1020 ± 105 | 15.7 ± 5.6 | 171,537 | 130,279 |
| 4 | AsCas12a | 5 | 22.5 ± 0.1 | 1862 ± 8 | 1376.8 ± 4.8 | 1419 ± 26 | 6.4 ± 0.9 | 642,982 | 2,247,820 |
| 5 | BrCas12b | 5 | 10.9 ± 0.0 | 1457 ± 8 | 1279.1 ± 6.5 | 1473 ± 29 | 7.5 ± 3.0 | 642,982 | 686,819 |
| 6 | Cas12i1 | 5 | 23.7 ± 0.2 | 1926 ± 6 | 1373.8 ± 9.0 | 1544 ± 21 | 7.5 ± 1.4 | 1,278,593 | 1,686,551 |
| 7 | LbCas12a | 5 | 16.2 ± 0.1 | 1657 ± 6 | 1341.5 ± 5.0 | 1604 ± 30 | 6.6 ± 1.8 | 642,982 | 1,436,737 |

![Web application benchmark](results/app_benchmark.png)

<!-- END AUTO -->
