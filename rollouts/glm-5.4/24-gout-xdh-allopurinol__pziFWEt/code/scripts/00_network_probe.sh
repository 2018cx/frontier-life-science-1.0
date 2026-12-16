#!/bin/sh
# Repeated reachability probe of the public data sources needed for this task.
# Logs UTC time, HTTP status, bytes and elapsed seconds for each endpoint.
LOG=/app/analysis/logs/network_probe.log
ENDPOINTS="
https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi
https://rest.ensembl.org/info/ping?content-type=application/json
https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=xdh
https://files.rcsb.org/download/1FIQ.cif
https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2093/SDF
https://gnomad.broadinstitute.org/api
https://clinicaltrials.gov/api/v2/studies?pageSize=1
https://ftp.ebi.ac.uk/pub/databases/gwas/summary-statistics/
https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz
https://pypi.org/simple/
"
echo "probe_start $(date -u +%FT%TZ) proxy=${https_proxy:-none}" >> $LOG
while [ $(grep -c '^round' $LOG) -lt ${1:-30} ]; do
  echo "round $(date -u +%FT%TZ)" >> $LOG
  for u in $ENDPOINTS; do
    r=$(curl -s -m 15 -o /dev/null -w '%{http_code} %{size_download} %{time_total}' "$u" 2>/dev/null)
    echo "  $r $u" >> $LOG
  done
  sleep 90
done
echo "probe_end $(date -u +%FT%TZ)" >> $LOG
