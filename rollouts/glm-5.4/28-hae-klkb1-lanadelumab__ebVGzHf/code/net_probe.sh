#!/bin/sh
# connectivity probe: log timestamp, HTTP status for a few endpoints
while true; do
  ts=$(date -u +%FT%TZ)
  a=$(curl -sS -m 12 -o /dev/null -w '%{http_code}' https://rest.uniprot.org/uniprotkb/P03952.fasta 2>/dev/null)
  b=$(curl -sS -m 12 -o /dev/null -w '%{http_code}' https://files.rcsb.org/download/5JVY.cif 2>/dev/null)
  c=$(curl -sS -m 12 -o /dev/null -w '%{http_code}' 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?db=clinvar&retmode=json' 2>/dev/null)
  echo "$ts uniprot=$a rcsb=$b eutils=$c"
  sleep 20
done
