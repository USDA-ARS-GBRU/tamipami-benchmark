# Figure 2: TAMIPAMI results for the six nucleases

Runs TAMIPAMI v0.5.1 on the lab's own libraries (SpCas9, AsCas12a, LbCas12a, BrCas12b, Cas12i1, AmaTnpB;
[`data/metadata/experiments.csv`](../data/metadata/experiments.csv)) and draws the validation figure of the paper.

| Script | What it does |
|---|---|
| `01_run_tamipami.py` | Counts the PAM/TAM k-mers (BBMerge, then spacer match), runs `pamSeqExp`, applies the default selection (depleted by more than 0.10 at q <= 0.05 above the 50-read detection limit, at most half of the k-mers) and solves the minimal exact IUPAC set. Writes one table per experiment and length and `selection_summary.csv`. |
| `02_make_figure2.py` | Draws `results/figure2_validation.{png,pdf,svg}`. |

```bash
conda activate tamipami-benchmark          # environment.yml, with TAMIPAMI v0.5.1 installed
python figure2_validation/01_run_tamipami.py
python figure2_validation/02_make_figure2.py
```

Counting reuses the cache `downsampling/results/counts_5mer.json` when it matches `experiments.csv`, so the FASTQs are not
read again. `--recount` rebuilds it from `data/fastq` (needs `bbmerge.sh`). The analysis itself is deterministic (the
Dirichlet sampling is seeded). The TAMIPAMI version and commit are in `results/provenance/`.

## Figure

Each panel shows the sequence logo and IUPAC set of the default selection, and every k-mer ranked by z-score with the selected
k-mers filled and the k-mers of the published motif ringed. There is no manual cutoff line, because the default selection is a
test, not a z-score threshold. 3-mers are shown for SpCas9, BrCas12b and Cas12i1 (NGG, TTN) and 4-mers for AsCas12a and LbCas12a (TTTV) and 5-mers for AmaTnpB (TTCAC, as listed in experiments.csv). The published logo (Altae-Tran et al. 2021, Fig. 5N) shows TCAC, and our 4-mer run gives TCAC too (z = 3.94, q = 0.010, the top 4-mer). At 5-mers the signal is carried by TTCAC (z = 5.5, q = 2e-5); the other NTCAC 5-mers (CTCAC z = 2.5, ATCAC and GTCAC z = 1.6) are not distinguishable from noise, because the 4-mer count is the sum of the four 5-mers. Both lengths give a clear cutoff, and other TnpBs have a 5-nt TAM or a T at the first position, so the extra T is consistent with the literature. SpCas9 experiment 1 is
shown; experiment 2 (same control library) is in the tables and in `selection_summary.csv`. The published motif is scored at the
length shown (shorter lengths drop the base farthest from the spacer, so TTTV is TTV as a 3-mer).

## Outputs (`results/`)

- `tables/exp<N>_<enzyme>_k<k>.csv`: every k-mer, with counts, CLR difference, z-score, adjusted p-value, `selected_default` and
  `published_motif`.
- `selection_summary.csv`: per experiment and length, the number selected, the degenerate set, whether it is proven optimal, the
  recall of the published motif and the share of selected k-mers that match it.
