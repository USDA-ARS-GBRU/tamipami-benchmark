# ht_demux: demultiplex the HT-PAMDA example reads

Splits the HT-PAMDA example FASTQs by sample using the P7 and P5 barcodes. The crate and binary are named
`fastq_barcode_splitter`.

```bash
# from htpamda/demux
cargo build --release
./target/release/fastq_barcode_splitter -i $HTPAMDA_REPO/fastqs -o ../data/example_demux_out               # lanes pooled
./target/release/fastq_barcode_splitter -i $HTPAMDA_REPO/fastqs -o ../data/example_demux_by_lane --per-lane  # one file per lane
```

`--help` lists the other options. [`design_notes.md`](design_notes.md) records the original read and barcode layout.
