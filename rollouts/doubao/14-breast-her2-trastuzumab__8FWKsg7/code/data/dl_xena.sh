#!/bin/sh
b="https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap"
for f in HiSeqV2.gz Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz Gistic2_CopyNumber_Gistic2_all_data.by_genes.gz BRCA_clinicalMatrix.gz; do
  echo "== $f =="
  curl -sL -m 900 -o "$f" -w "http=%{http_code} size=%{size_download}\n" "$b/$f"
done
