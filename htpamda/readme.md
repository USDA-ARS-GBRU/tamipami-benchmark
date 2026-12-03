# HT-PAMDA comparison

Code and data for comparing TAMIPAMI with HT-PAMDA (Walton et al., *Science* 2020) on the HT-PAMDA example data
(WT SpCas9, SpG, SpRY). It comes from the `analysis-branch` of the
[USDA-ARS-GBRU/HT-PAMDA](https://github.com/USDA-ARS-GBRU/HT-PAMDA) fork (a fork of
[kleinstiverlab/HT-PAMDA](https://github.com/kleinstiverlab/HT-PAMDA)), with its history.

| Folder | What it is |
|---|---|
| [`demux/`](demux/) | Rust program that splits the example reads by sample (`ht_demux`; `Cargo.toml`, `src/main.rs`) |
| [`data/`](data/) | `example_demux_out/` (demultiplexed FASTQs, 31 MB), `barcode_csv/`, `Walton_2021_full_runs.csv` (the full SRA runs) |
| [`normalization_comparison/`](normalization_comparison/) | HT-PAMDA with the original code (`master`) and with the corrected enrichment normalization (`proposed-fixes`); writes `figures/rates_original.csv` and `rates_corrected.csv`, the references for the comparison. See `NORMALIZATION_EFFECTS.md` |
| [`tamipami_comparison/`](tamipami_comparison/) | TAMIPAMI against HT-PAMDA: precision/recall, strong-PAM recovery on disjoint reads, canonical NGG, depth downsampling. Start with its [`README.md`](tamipami_comparison/README.md); tables are in `results/SUMMARY.md` |
| [`earlier_comparison/`](earlier_comparison/) | An earlier, simpler comparison from the TAMIPAMI repository, kept for reference. `tamipami_comparison/` supersedes it |

## Getting the exact inputs

The comparison needs three things that are not committed here.

1. **A clone of the HT-PAMDA fork**, which holds the original code and the raw example FASTQs
   (`fastqs/example_PAMDA_data` and `fastqs/example_PAM_library`, tracked in git):
   ```bash
   git clone https://github.com/USDA-ARS-GBRU/HT-PAMDA.git
   export HTPAMDA_REPO=$PWD/HT-PAMDA
   ```
   The scripts use these commits, which are recorded in `tamipami_comparison/results/htpamda_lane_halves/provenance.txt`:
   `master` at `f215a53` (unmodified HT-PAMDA, the primary reference) and `proposed-fixes` at `5472048` (corrected
   normalization, a sensitivity check). Give them local branch names `master` and `proposed-fixes`.
2. **The HT-PAMDA environment**, only for the two scripts that run HT-PAMDA itself
   (`normalization_comparison/run_comparison.sh` and `tamipami_comparison/02_run_htpamda_lane_splits.sh`). Use the
   fork's `environment.yml` (`htpamdaenv`, Python 3.8). On Apple Silicon it needs `CONDA_SUBDIR=osx-64`.
3. **The per-lane demultiplexed reads**, only to rebuild the k-mer counts (`tamipami_comparison/01_count_kmers.py`).
   Build them with `demux/` (`cargo build --release`, then `--per-lane`, see the comparison README) into
   `htpamda/data/example_demux_by_lane/`. The counts that result are committed in
   `tamipami_comparison/results/counts`, so `03` to `07` run without this step.

TAMIPAMI itself is the version under test; see the [top-level readme](../readme.md#installing-tamipami).
