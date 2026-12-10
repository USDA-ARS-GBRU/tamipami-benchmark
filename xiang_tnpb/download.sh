#!/usr/bin/env bash
# Download the Xiang et al. TnpB TAM screen (PRJNA937454, SRR23592528..SRR23592606) into xiang_tnpb/tnpb_tam/.
# Can be run from any directory. Needs prefetch and fasterq-dump (SRA Toolkit). Runs already downloaded are skipped.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"   # the SRR*/ prefetch folders and tnpb_tam/ stay inside xiang_tnpb/
mkdir -p tnpb_tam
for i in {23592528..23592606}; do
  run="SRR$i"
  if [[ -s "tnpb_tam/${run}_1.fastq.gz" && -s "tnpb_tam/${run}_2.fastq.gz" ]]; then
    echo "$run: present, skipped"
    continue
  fi
  prefetch "$run"
  fasterq-dump --split-files --threads 4 --force --outdir tnpb_tam "$run"
  gzip -f "tnpb_tam/${run}_1.fastq" "tnpb_tam/${run}_2.fastq"
done
