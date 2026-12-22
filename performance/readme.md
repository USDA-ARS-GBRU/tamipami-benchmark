# Benchmarking performance of TamiPami

Nothing here hard codes a version. Each benchmark target is a git *ref*: by default the most recent
release tag. Result files are named from `git describe`
(for example `results/cli_v0.5.0.csv`) and each has a `.meta.json` sidecar recording the commit, tags,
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

## What is measured

Both benchmarks use TAMIPAMI's default selection (depleted by more than 0.10 at BH q <= 0.05, 50-read detection limit,
at most 50% of k-mers), so degenerate sequences are computed for the k-mers a user would get. The tables are in the
block at the end of this file. Check the per-run CSV files before quoting a mean, since occasional stalls of the
machine inflate it.

## Command line benchmarking

```bash
python run_benchmark.py --ref v0.5.0 --num_runs 5   # any tag, branch or commit; default: latest tag
```

Runs `process` then `predict` for every row of `../data/metadata/experiments.csv` (FASTQ in `../data/fastq`)
and reports wall time, peak memory and average CPU of the whole process tree (including the `bbmerge.sh`
Java child). `predict` runs with its default selection (no `--cutoff`). CPU is total CPU time over wall time (100% = one core busy).

## Web application benchmarking

```bash
python benchmark_app_chrome.py --ref v0.5.0 --num-runs 5 --headless  # same --ref options
```

For each ref the script starts its own `tamipami serve` on a free port and drives the real UI with
[Selenium](https://www.selenium.dev/documentation/), recording elapsed time and the server-side and browser-side
memory and CPU. The app does not cache FASTQ processing, so every submission is a first run. The app keeps its
default selection, and timing runs from the submit click until the page is complete, including the degenerate
sequences and logo of every k-mer length.

## Summaries and figures

```bash
python summarize_benchmarks.py
```

Rebuilds the tables and PNG figures in `results/` from whatever result files exist and rewrites the
block below. For publication-style ggplot2 figures (PNG and PDF) and styled HTML tables in `results/R/`, run
`Rscript summarize_benchmarks.R` (needs R with ggplot2, dplyr, tidyr, readr, patchwork, kableExtra, jsonlite and scales).

Degenerate-sequence solver benchmarks are in
[`../degenerate_solver/`](../degenerate_solver/README.md) and [`../degenerate_multi/`](../degenerate_multi/README.md).

<!-- BEGIN AUTO -->
Pending: run both benchmarks, then `python summarize_benchmarks.py`.

<!-- END AUTO -->
