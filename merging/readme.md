# What does BBMerge's error correction change?

TAMIPAMI merges each read pair with BBMerge before counting PAM/TAM k-mers. These scripts ask what that merging does to
the result.

- `run_merging_benchmark.py` analyzes the same merged read pairs two ways, so there is no sampling noise: the **raw R1**
  (the original forward read) and **corrected R1** (the merged read cut to R1's length, after BBMerge's error
  correction). It reports per library the pairs, merged pairs and reads changed by correction, and per experiment and k
  (3, 4, 5) how the PAM counts, composition, z-score ranks, selected k-mers and recovery of the published motif change.
- `run_merge_params.py` compares merge strategies and parameters against the published motif, at each library's own depth
  and thinned to the same depth, and caches the counts in `results/param_counts.json`.
- `run_merge_kmers.py` reads that cache and scores each strategy (ROC AUC, AUPRC, the default cutoff and BH selection)
  against the published motif.

```bash
python merging/run_merging_benchmark.py --fastq-dir data/fastq --jobs 4
python merging/run_merge_params.py --fastq-dir data/fastq --jobs 4 --reps 10
python merging/run_merge_kmers.py --reps 10
```

They need `data/fastq` (see [`../data/readme.md`](../data/readme.md)), `bbmerge.sh` on PATH, and the installed TAMIPAMI.
