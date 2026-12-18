#!/bin/sh
sha=/app/analysis/logs/raw_checksums.log
md5sum /app/data/raw/crispr_gene_effect_24q4.csv /app/data/raw/model_24q4.csv /app/data/raw/profiles_24q4.csv /app/data/raw/OmicsCNSegmentsProfile.csv /app/data/raw/gse292620_H2052_counts.txt.gz /app/data/raw/gse292620_H2452_counts.txt.gz /app/data/raw/gse292620_H28_counts.txt.gz /app/data/raw/gencode.v39.basic.annotation.gtf.gz /app/data/raw/6F7B.cif /app/data/raw/5DMZ.cif /app/data/raw/6F7B_validation.xml /app/data/raw/CVQ_ccd.cif /app/data/raw/pubchem_bay.sdf /app/data/raw/pubchem_bay.json > "$sha"
cat "$sha"
