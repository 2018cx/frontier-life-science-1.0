#!/bin/sh
# background probe: log timestamped reachability of public data hosts
while true; do
  ts=$(date -u +%FT%TZ)
  for u in https://rest.uniprot.org/uniprotkb/P20648.fasta https://pypi.org/simple/pip/ https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi https://files.rcsb.org/download/7VHS.cif https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/4594/property/MolecularFormula/JSON https://storage.googleapis.com/adult-gtex/bulk-gex_v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz; do
    c=$(curl -s -m 10 -o /dev/null -w "%{http_code}/%{size_download}" "$u")
    echo "$ts $c $u" >> /app/analysis/net_probe.log
    case "$c" in 2*) echo "$ts UP $u" >> /app/analysis/net_up.flag;; esac
  done
  sleep 20
done
