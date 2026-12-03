# Zhang-lab TnpB TAM screen

Benchmark of TAMIPAMI on the published TnpB/IS200/IS605 TAM screen (Zhang lab,
[PRJNA937454](https://www.ncbi.nlm.nih.gov/bioproject/937454), *Nature Biotechnology* 2023, 79 runs): an E. coli plasmid
interference assay with a 5' N5 TAM library and one shared control, `TAM_NC` (SRR23592606).

- 28 systems with a TAM reported in the paper (`active_28`), 36 with none (`no_signal_36`, used as same-library
  negatives) and 14 without one in the paper (`denovo_14`). `runs.tsv` lists every run; `truth_tams.tsv` the 28 TAMs.
- Selection is BH q <= 0.05 (not the automatic cutoff); `results/` holds the per-run k-mer tables, calibration and `report.txt`.

## Getting the exact files

```bash
bash zhang_tnpb/download.sh      # SRR23592528..SRR23592606 with prefetch + fasterq-dump, into zhang_tnpb/tnpb_tam/ (about 2.4 GB)
```

Not committed (see `.gitignore`): the FASTQs (`tnpb_tam/`), the SRA prefetch folders (`SRR*/`) and the publisher's
paper and supplements (`docs/`, from <https://doi.org/10.1038/s41587-023-01857-x>; the supplementary tables give the
TAM for each system).

## Running

```bash
python zhang_tnpb/run_zhang_tamipami.py --jobs 3                 # all 79 runs, writes results/
python zhang_tnpb/run_zhang_tamipami.py --plot-only              # redraw the figures from results/
python zhang_tnpb/run_zhang_tamipami.py --control pooled --out zhang_tnpb/results_pooled
```

`TAMIPAMI_REPO=/path/to/tamipami` runs a checkout instead of the installed package.
`TAM_NC` has its own bottleneck and is depleted at TTAC/TTTAC in all 36 negatives, which affects the TTAC enzymes
(ISBce3, ISCbt1, ISClte2, ISNsp2, ISNsp3); `--control pooled` is the sensitivity analysis for this. Selection needs about
100 reads per 5-mer in the control (`reads_per_5mer` in `runs.tsv`).
