# RTW554 control 2: how much NGG is missing (TAMIPAMI v0.5.0)

Script: `null_control/rtw554_dose.py` (bootstrap seed 20261207, 5,000 resamples). All comparisons are against control 1.

## Answer

**About half (0.51; 95% bootstrap interval 0.50-0.52) of NGG-bearing molecules are missing from control 2.**
This is 1 - the NGG share ratio relative to non-NGG k-mers, and needs no experiment. The interval covers counting noise
only, not library-to-library variation (there is one pair of libraries).

## k = 3 ranking

AGG, CGG, GGG and TGG are exactly the top four by depletion in all three comparisons.

| vs. control 1 | lowest NGG z | 5th 3-mer | z of 5th |
|---|---|---|---|
| control 2 | 23.3 | GAG | 6.3 |
| experiment 1 | 57.5 | GCG | 2.6 |
| experiment 2 | 38.9 | GAG | 10.0 |

## Regression of control-2 ratios on experiment ratios

| k | experiment | log-log slope (bootstrap 95%) | linear slope (bootstrap 95%) |
|---|---|---|---|
| 3 | 1 | 0.36 (0.35-0.37) | 0.59 (0.58-0.60) |
| 3 | 2 | 0.54 (0.53-0.56) | 0.69 (0.68-0.70) |
| 4 | 1 | 0.35 (0.34-0.36) | 0.59 (0.58-0.60) |
| 4 | 2 | 0.54 (0.53-0.55) | 0.69 (0.67-0.70) |
| 5 | 1 | 0.34 (0.33-0.35) | 0.58 (0.56-0.58) |
| 5 | 2 | 0.55 (0.53-0.56) | 0.70 (0.68-0.71) |

- **The log-log slope is not the fraction depleted.** A mixture of uncut and cut molecules is linear in abundance, not in
  log abundance, and the slope changes with how strongly the chosen experiment cut. Experiment 2's 0.54 is near 0.51 but
  should not be read as confirming it.
- The linear slope is the fraction f in "control 2 = (1 - f) control 1 + f experiment". It also depends on the experiment
  (a weaker cut needs a larger f to explain the same loss).
- The slopes rest mainly on the gap between the NGG and non-NGG groups. OLS intervals are in `rtw554_dose_fits.csv`.

## k = 4 and 5

The pooled NGG, NGGN and NGGNN fractions are the same reads, so their agreement (0.51) is automatic and is not a test.
The test is the spread of the individual k-mers (survival = control 2 / control 1; 1 = nothing missing):

| set | k-mers | median survival | range | SD observed | SD from counting noise |
|---|---|---|---|---|---|
| NGG | 4 | 0.48 | 0.46-0.54 | 0.036 | 0.009 |
| NGGN | 16 | 0.49 | 0.43-0.61 | 0.048 | 0.019 |
| NGGNN | 64 | 0.49 | 0.38-0.76 | 0.067 | 0.038 |

All are depleted, centered near one half, but **not by one identical fraction**: the spread exceeds counting noise.

- All 16 NGGN are the top 16 in each comparison.
- At k = 5, 63 of 64 NGGNN are in the top 64 for control 2 and experiment 2 (all 64 for experiment 1). The intruder is
  AATTC (not NGG; z 8.2 in control 2, 7.6 in experiment 2, 0.2 in experiment 1). Its cause was not investigated.

## Sentence for Supp S3C

> RTW554 control 2 was excluded as a null control because, relative to control 1, it had lost about half of its NGG PAM
> molecules (0.51; 95% bootstrap interval for counting noise, 0.50-0.52), with AGG, CGG, GGG and TGG the four most
> depleted 3-mers, consistent with partial SpCas9 digestion.

## Tables

`rtw554_dose_ranks.csv` (every k-mer), `_top.csv`, `_fits.csv`, `_ngg.csv`; provenance in `provenance/rtw554_dose.json`.
