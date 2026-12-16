#!/bin/sh
# Usage: geo_search.sh "query" retmax
q=$(python3 -c 'import sys,urllib.parse;print(urllib.parse.quote(sys.argv[1]))' "$1")
n=${2:-50}
curl -sS --max-time 90 --doh-url https://1.1.1.1/dns-query "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=${q}&retmax=${n}&retmode=json" > /app/analysis/raw/esearch.json
ids=$(python3 - <<'PY'
import json
x=json.load(open('/app/analysis/raw/esearch.json'))
print(','.join(x['esearchresult']['idlist']))
PY
)
[ -n "$ids" ] || exit 0
curl -sS --max-time 90 --doh-url https://1.1.1.1/dns-query "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=${ids}&retmode=json" > /app/analysis/raw/esummary.json
python3 - <<'PY'
import json
x=json.load(open('/app/analysis/raw/esummary.json'))['result']
for i in x['uids']:
 r=x[i]
 print('\t'.join([i, r.get('accession',''), r.get('title','').replace('\t',' '), str(r.get('n_samples','')), r.get('taxon','')]))
PY
