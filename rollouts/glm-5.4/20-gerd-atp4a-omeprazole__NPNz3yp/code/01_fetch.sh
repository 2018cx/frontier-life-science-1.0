#!/bin/sh
# Raw-data acquisition. Every file is fetched from the primary archive with curl;
# failures are logged rather than silently skipped.
set -u
RAW=/app/data/raw
mkdir -p "$RAW"
LOG=$RAW/fetch.log
: > "$LOG"

f() { # f <outfile> <url>
  out="$RAW/$1"; url="$2"
  if [ -s "$out" ]; then echo "SKIP $1" >> "$LOG"; return 0; fi
  code=$(curl -sL -m 900 --retry 3 -o "$out" -w "%{http_code}" "$url")
  echo "$code $(stat -c %s "$out" 2>/dev/null) $1 $url" >> "$LOG"
}

# ---- GTEx v8 median TPM per tissue (bulk RNA-seq, 54 tissues, 17,382 samples) ----
f gtex_median_tpm.gct.gz "https://storage.googleapis.com/adult-gtex/bulk-gex_v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
f gtex_gene_model.gtf.gz "https://storage.googleapis.com/adult-gtex/bulk-gex_v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_annotation_gtf_v26.gtf.gz"

# ---- UniProt canonical sequences (human) ----
for g in ATP4A ATP4B ATP12A ATP2A1 ATP2A2 ATP2A3 ATP1A1 ATP1A2 ATP1A3 ATP1A4 ATP6V1B2 HRH2 HRH1 CHRM1 CHRM3 CCKBR GAST SST KCNQ1 SLC26A9 CFTR ATP6V0A4; do
  f "uniprot_${g}.fasta" "https://rest.uniprot.org/uniprotkb/search?query=gene_exact:${g}%20AND%20organism_id:9606%20AND%20reviewed:true%20AND%20canonical:true&format=fasta"
done

# ---- Protein structures: every PDB entry that contains the gastric ATPase alpha subunit ----
f rcsb_search_atp4a.json "https://search.rcsb.org/rcsbsearch/v2/query?json=%7B%22query%22%3A%7B%22type%22%3A%22terminal%22%2C%22service%22%3A%22text%22%2C%22parameters%22%3A%7B%22attribute%22%3A%22rcsb_polymer_entity_container_identifiers.uniprot_ids%22%2C%22operator%22%3A%22exact_match%22%2C%22value%22%3A%22P20648%22%7D%7D%2C%22request_options%22%3A%7B%22return_all_hits%22%3Atrue%7D%2C%22return_type%22%3A%22entry%22%7D"
f rcsb_search_atp4b.json "https://search.rcsb.org/rcsbsearch/v2/query?json=%7B%22query%22%3A%7B%22type%22%3A%22terminal%22%2C%22service%22%3A%22text%22%2C%22parameters%22%3A%7B%22attribute%22%3A%22rcsb_polymer_entity_container_identifiers.uniprot_ids%22%2C%22operator%22%3A%22exact_match%22%2C%22value%22%3A%22P51164%22%7D%7D%2C%22request_options%22%3A%7B%22return_all_hits%22%3Atrue%7D%2C%22return_type%22%3A%22entry%22%7D"

# ---- PubChem identity records (SDF with 3D coordinates and computed properties) ----
for n in omeprazole esomeprazole lansoprazole pantoprazole rabeprazole vonoprazan SCH28080 famotidine; do
  f "pubchem_name_${n}.json" "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/${n}/cids/JSON"
done

# ---- AlphaFold DB model of human ATP4A ----
f alphafold_P20648.json "https://alphafold.ebi.ac.uk/api/prediction/P20648"

# ---- ATP4A orthologs (to test conservation of the catalytic and luminal-cysteine residues) ----
for sp in 9598 9823 9615 10116 10090 9031; do
  f "uniprot_ATP4A_tax${sp}.fasta" "https://rest.uniprot.org/uniprotkb/search?query=gene_exact:ATP4A%20AND%20organism_id:${sp}%20AND%20reviewed:true&format=fasta"
done

echo FETCH_DONE >> "$LOG"
