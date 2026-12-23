# tamipami-benchmark

Benchmarks, validation analyses and data for [TAMIPAMI](https://github.com/USDA-ARS-GBRU/tamipami), the software that
identifies PAM/TAM recognition sequences of Cas/TnpB nucleases from paired-end sequencing of an uncut control and a cut
experimental plasmid library. The software lives in its own repository; this one holds everything used to evaluate it.

The git history of the benchmark code from the tamipami repository and of the `analysis-branch` of the
[HT-PAMDA fork](https://github.com/USDA-ARS-GBRU/HT-PAMDA) is preserved.

## What is here

| Folder | Question it answers | Needs |
|---|---|---|
| [`performance/`](performance/readme.md) | How long does TAMIPAMI take, and how much memory does it use (CLI and web app)? | `data/fastq`, a tamipami checkout with its release tag |
| [`null_control/`](null_control/README.md) | What does TAMIPAMI call when there is no cutting (control vs. control, SpCas9 replicates)? | `data/fastq` |
| [`downsampling/`](downsampling/README.md) | How does the result depend on sequencing depth? | `data/fastq` |
| [`merging/`](merging/readme.md) | What does BBMerge's error correction change? | `data/fastq`, `bbmerge.sh` |
| [`degenerate_solver/`](degenerate_solver/README.md), [`degenerate_multi/`](degenerate_multi/README.md) | Is the degenerate (IUPAC) sequence solver exact, and how fast is it? | nothing external |
| [`xiang_tnpb/`](xiang_tnpb/readme.md) | Does TAMIPAMI recover the TAMs of 28 published TnpB/IS200/IS605 systems, and what does it call for 36 with no signal? | download of 79 published runs |
| [`ablation_null_se/`](ablation_null_se/readme.md) | What do the Hauck-Donner fix and the selection rule change? | the Xiang and HT-PAMDA counts (committed) |
| [`parameter_grid/`](parameter_grid/readme.md) | How sensitive are the calls to the selection thresholds (parameter grid, leave one family out)? | the committed counts of the other analyses |
| [`htpamda/`](htpamda/readme.md) | Do the PAMs TAMIPAMI selects agree with those HT-PAMDA calls cleaved (WT SpCas9, SpG, SpRY)? | counts (committed); raw FASTQs only to rebuild them |
| [`figure2_validation/`](figure2_validation/README.md) | Figure 2: what does TAMIPAMI select for the six nucleases of the lab's own libraries (SpCas9, AsCas12a, LbCas12a, BrCas12b, Cas12i1, AmaTnpB)? | `data/fastq` (or the cached counts in `downsampling/results`) |
| [`figure3_performance/`](figure3_performance/README.md) | Figure 3: how well does the default selection perform (HT-PAMDA concordance, Xiang screen, negative controls, detection limit)? | the committed results of `htpamda/`, `xiang_tnpb/`, `null_control/` and `downsampling/` |
| [`figure4_solver/`](figure4_solver/README.md) | Figure 4: is the degenerate-sequence solver exact and fast? | the committed results of `degenerate_solver/` and `degenerate_multi/` |
| [`data/`](data/readme.md) | Metadata, and how to download the exact FASTQs | SRA Toolkit |

Each folder has its own readme with the commands, inputs and outputs. Results are written to the folder's `results/` (`degenerate_multi/` writes to its `bench_*/` folders).

## Installing TAMIPAMI

The benchmarks run the version of TAMIPAMI under test, which is not bundled here. The current results are for **v0.5.1**. v0.5.1 only changes how the histogram is coloured (its changelog: z-scores, p-values and the selection are unchanged from v0.5.0), so analyses run on v0.5.0 are still valid; each run's provenance file records the version it used (Figure 2 was rerun on v0.5.1 and gave identical tables).
The version, commit, command-line arguments and date of each run are written to `<folder>/results/provenance/*.json`
(`performance/results/*.meta.json` for the performance benchmarks).

```bash
conda env create -f environment.yml
conda activate tamipami-benchmark
pip install git+https://github.com/USDA-ARS-GBRU/tamipami.git@v0.5.1     # the release under test
```

To benchmark a local checkout (a branch, or a release tag in a worktree), clone tamipami next
to this repository, or point `TAMIPAMI_REPO` at it:

```bash
git clone https://github.com/USDA-ARS-GBRU/tamipami.git ../tamipami
export TAMIPAMI_REPO=$PWD/../tamipami
```

`performance/` and `ablation_null_se/` need the git history of that checkout (release tags, and the code before a change).
The other scripts import the installed package.

## Getting the data

See [`data/readme.md`](data/readme.md). In short:

```bash
python data/download_fastq.py --run         # the TAMIPAMI paper FASTQs (PRJNA1298332) into data/fastq
bash xiang_tnpb/download.sh                 # the Xiang TnpB screen (PRJNA937454) into xiang_tnpb/tnpb_tam
```

and, for HT-PAMDA, a clone of the HT-PAMDA fork at the commits given in [`htpamda/readme.md`](htpamda/readme.md).
FASTQs are not committed. The Xiang results and the HT-PAMDA counts are, so the comparisons in `ablation_null_se/` and
most of `htpamda/` can be rerun without any download.

## Conventions

- "Default selection" means TAMIPAMI v0.5.0/v0.5.1's default calls: depleted by more than 0.10 at Benjamini-Hochberg q <= 0.05,
  tested only above a 50-read detection limit. It is the primary result; plain BH (q <= 0.05) is reported for comparison.
- Scripts are run from the repository root (`python <folder>/<script>.py`) unless a folder readme says otherwise.
- Everything with a random element (Dirichlet sampling, bootstraps, downsampling) is seeded.
- American English throughout.
