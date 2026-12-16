#!/bin/sh
cd /app/data/raw/bioconductor
curl -sS -o EnsDb.Hsapiens.v86_2.99.0.tar.gz "https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/release/data/annotation/src/contrib/EnsDb.Hsapiens.v86_2.99.0.tar.gz"
curl -sS -o org.Hs.eg.db_3.24.6.tar.gz "https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/release/data/annotation/src/contrib/org.Hs.eg.db_3.24.6.tar.gz"
curl -sS -o BSgenome.Hsapiens.UCSC.hg38_1.4.5.tar.gz "https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/release/data/annotation/src/contrib/BSgenome.Hsapiens.UCSC.hg38_1.4.5.tar.gz"
ls -l
