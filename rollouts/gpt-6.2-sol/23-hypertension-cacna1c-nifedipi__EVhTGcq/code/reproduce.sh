#!/bin/sh
# Run from /app after installing analysis/requirements.txt.
set -eu
mkdir -p data/raw analysis/logs analysis/tables
get() {
    if [ ! -s "$2" ]; then
        curl -fLsS --retry 2 --max-time 300 "$1" -o "$2.part"
        mv "$2.part" "$2"
    fi
}
get 'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz' data/raw/gtex_v8_median.gct.gz
get 'https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeq;chrom=chr12;start=1900000;end=3000000' data/raw/refseq_locus.json
get 'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_I9_HYPTENS.gz.tbi' data/raw/fg_htn.tbi
for p in 6JP5 8WE8 8WE6 8HMB 8HLP; do
    get "https://files.rcsb.org/download/$p.cif" "data/raw/$p.cif"
done
for p in C5U NIF; do
    get "https://files.rcsb.org/ligands/view/$p.cif" "data/raw/$p.cif"
done
get 'https://files.wwpdb.org/pub/emdb/structures/EMD-9866/map/emd_9866.map.gz?full=1' data/raw/emd_9866_full.map.gz
get 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/4485/property/MolecularFormula,InChIKey/JSON' data/raw/pubchem_4485.json
get 'https://ndownloader.figshare.com/files/28858929' data/raw/tang_thesis.pdf
get 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=M67515%2CAF370010&rettype=gb&retmode=text' data/raw/tang_constructs.gb
python analysis/vascular_archive.py _README.md Data_Directory.xlsx Panel_G_Results.xlsx Panel_F_Results.xlsx
python analysis/fetch_finngen.py
python analysis/fetch_finngen.py npr3 5 32211321 33291720
python analysis/fetch_finngen.py umod 16 19833051 20852715
python analysis/fetch_finngen.py cacna1d 3 52994611 54313733
for script in vascular expression_genetics structure_search structure map_check digitize_clamp; do
    python "analysis/$script.py" > "analysis/logs/$script.log"
done
