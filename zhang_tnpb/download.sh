mkdir -p tnpb_tam
for i in {23592528..23592606}; do
  prefetch SRR$i && fasterq-dump --split-files --threads 4 --outdir tnpb_tam SRR$i && gzip tnpb_tam/SRR${i}_*.fastq
done