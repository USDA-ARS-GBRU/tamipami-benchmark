# Data

Everything the benchmarks read is either in this repository (small files) or fetched by a script (FASTQs).
Nothing under `data/fastq/` is committed.

## TAMIPAMI paper FASTQs (BioProject PRJNA1298332)

[PRJNA1298332](https://www.ncbi.nlm.nih.gov/bioproject/1298332): paired-end sequencing of the control (uncut) and
experimental (cut) plasmid libraries for SpyCas9, AsCas12a, LbCas12a, BrCas12b, Cas12i1 and AmaTnpB, 12 runs,
SRR34761000 to SRR34761011 (24 files, about 1.5 GB).

```bash
conda activate tamipami-benchmark
python data/download_fastq.py            # lists the 24 files and the runs they come from
python data/download_fastq.py --run      # downloads with the SRA Toolkit and writes data/fastq/<name>.fastq.gz
```

[`metadata/experiments.csv`](metadata/experiments.csv) is the key. Each row is one experiment: the enzyme, its control
library (`RTW554` or `RTW574`), the PAM/TAM, and for each of `cont1`, `cont2`, `exp1`, `exp2` the local file name the
scripts use and, in the matching `*_sra` column, the SRA file it was downloaded as. `download_fastq.py` applies exactly
this mapping, so the file names in `data/fastq/` match what the scripts expect.

Notes that affect results:

- **Control library RTW554_2** (`LibraryRTW554_*_002`, `SRR34761010`) was potentially contaminated (about half of its NGG molecules are missing; see `null_control/README.md`) and is not used as a control.
  SpCas9 experiment 2 uses RTW554 control 1 (see `experiments.csv`). Because no experiment uses it, it is listed in
  [`metadata/extra_files.csv`](metadata/extra_files.csv); the download script fetches it too, since
  [`../null_control/`](../null_control/README.md) examines it.
- The four `sample1k_*` FASTQs (1,000 read pairs each) are a small example that lives in the
  [tamipami](https://github.com/USDA-ARS-GBRU/tamipami) repository, not here.

## Other datasets

| Dataset | Where | How to get it |
|---|---|---|
| Zhang-lab TnpB TAM screen (79 runs) | [`zhang_tnpb/`](../zhang_tnpb/readme.md) | `bash zhang_tnpb/download.sh` (PRJNA937454) |
| HT-PAMDA example data (WT SpCas9, SpG, SpRY) | [`htpamda/`](../htpamda/readme.md) | counts are committed; raw FASTQs from the HT-PAMDA fork at a pinned commit |

## Metadata files

- [`metadata/experiments.csv`](metadata/experiments.csv), [`.xlsx`](metadata/experiments.xlsx): experiment table described above.
- [`metadata/extra_files.csv`](metadata/extra_files.csv): FASTQs outside the experiment table that a benchmark reads.
- [`metadata/Model.organism.animal.1.0.xlsx`](metadata/Model.organism.animal.1.0.xlsx): the NCBI BioSample metadata file.
- [`metadata/SRA_metadata.xlsx`](metadata/SRA_metadata.xlsx): SRA metadata uploaded for the deposition.
- [`metadata/SRA-metadata-15476171-processed-ok.xlsx`](metadata/SRA-metadata-15476171-processed-ok.xlsx): the same, with the NCBI identifiers.
- [`metadata/experiment_test.csv`](metadata/experiment_test.csv): a one-experiment table for testing the scripts.

## Simulation

[`../archive/simulation/sim_data.py`](../archive/simulation/sim_data.py) generates synthetic count data from a negative binomial
distribution. It was used for early development and is archived.
