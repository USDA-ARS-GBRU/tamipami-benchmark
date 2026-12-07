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

Results are for TAMIPAMI v0.5.0. Calls are TAMIPAMI's default selection (primary), with plain BH (q <= 0.05) and the
automatic cutoff for comparison. The two SpCas9 experiments are labelled "SpCas9 (exp 1)" and "SpCas9 (exp 2)".

## Results

- **Ranking:** no merge strategy or setting differs detectably from raw R1 in AUC or AUPRC against the published motif at
  native depth: every 95% paired bootstrap interval spans 0 ([`results/SUMMARY_kmers.md`](results/SUMMARY_kmers.md)).
- **Reads affected:** merging finds the spacer in an extra 1.4-1.7% of AmaTnpB pairs and 3.7-3.8% of Cas12i1 pairs, and in
  under 0.3% elsewhere. Correction changes the PAM call in 1.8-6.8% of pairs, and in about 16% for Cas12i1.
- **Corrected vs. raw R1:** z-scores have a rank correlation of 0.92-0.998. The default selections have a Jaccard overlap of
  at least 0.85 wherever both call something, except AmaTnpB at k = 5.
- **AmaTnpB at k = 5** has a single motif k-mer (TTCAC) at about 115 expected reads. With raw R1 it narrowly misses the default
  selection (z = 4.3; plain BH calls it) and with corrected R1 it is called (z = 5.5). In thinned replicates its recall under
  the default selection ranges from 0.4 to 1.0 across strategies with large replicate-to-replicate SDs, so these data do not
  rank the strategies.
- At each library's own depth, the default selection recovers the motif in every other experiment and strategy
  ([`results/SUMMARY_params.md`](results/SUMMARY_params.md)).

## Run

```bash
python merging/run_merging_benchmark.py --fastq-dir data/fastq --jobs 4
python merging/run_merge_params.py --fastq-dir data/fastq --jobs 4 --reps 10
python merging/run_merge_kmers.py --reps 10
```

They need `data/fastq` (see [`../data/readme.md`](../data/readme.md)), `bbmerge.sh` on PATH, and the installed TAMIPAMI.
