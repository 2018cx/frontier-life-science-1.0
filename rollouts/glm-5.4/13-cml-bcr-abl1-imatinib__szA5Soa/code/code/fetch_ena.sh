#!/bin/sh
cd /app/data/raw/ena
curl -sL --retry 3 -C - -o SRR30686373_1.fastq.gz 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR306/073/SRR30686373/SRR30686373_1.fastq.gz' && echo done SRR30686373_1.fastq.gz $(stat -c %s SRR30686373_1.fastq.gz)
curl -sL --retry 3 -C - -o SRR30686374_1.fastq.gz 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR306/074/SRR30686374/SRR30686374_1.fastq.gz' && echo done SRR30686374_1.fastq.gz $(stat -c %s SRR30686374_1.fastq.gz)
curl -sL --retry 3 -C - -o SRR13177316.fastq.gz 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR131/016/SRR13177316/SRR13177316.fastq.gz' && echo done SRR13177316.fastq.gz $(stat -c %s SRR13177316.fastq.gz)
curl -sL --retry 3 -C - -o ERR12143222.fastq.gz 'https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR121/022/ERR12143222/ERR12143222.fastq.gz' && echo done ERR12143222.fastq.gz $(stat -c %s ERR12143222.fastq.gz)
curl -sL --retry 3 -C - -o SRR30686312_1.fastq.gz 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR306/012/SRR30686312/SRR30686312_1.fastq.gz' && echo done SRR30686312_1.fastq.gz $(stat -c %s SRR30686312_1.fastq.gz)
