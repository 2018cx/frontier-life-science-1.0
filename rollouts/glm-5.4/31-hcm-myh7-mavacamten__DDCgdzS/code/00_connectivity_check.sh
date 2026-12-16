#!/bin/sh
# Re-runnable connectivity check. Writes one line per probe to analysis/logs/connectivity.log
# Format: <utc time> <scheme> <host> <curl exit code> <http code> <seconds>
LOG=/app/analysis/logs/connectivity.log
{
echo "# connectivity probes started $(date -u +%FT%TZ)"
for h in rest.uniprot.org rest.ensembl.org eutils.ncbi.nlm.nih.gov pubchem.ncbi.nlm.nih.gov files.rcsb.org search.rcsb.org data.rcsb.org api.gnomad.broadinstitute.org gtexportal.org;
do
  for scheme in https http; do
    if [ "$scheme" = https ]; then url="https://$h/"; else url="http://$h/"; fi
    out=$(curl -s -m 15 -o /dev/null -w "%{http_code} %{time_total}" "$url" 2>/dev/null); rc=$?
    echo "$(date -u +%FT%TZ) $scheme $h rc=$rc $out"
  done
done
echo "# direct egress without proxy (IP literal, no DNS needed)"
out=$(curl -s -m 10 --noproxy '*' -o /dev/null -w "%{http_code} %{time_total}" https://1.1.1.1/ 2>/dev/null); rc=$?
echo "$(date -u +%FT%TZ) direct-https 1.1.1.1 rc=$rc $out"
echo "# DNS resolution"
if getent hosts rest.uniprot.org >/dev/null 2>&1; then echo "$(date -u +%FT%TZ) dns rest.uniprot.org OK"; else echo "$(date -u +%FT%TZ) dns rest.uniprot.org FAIL"; fi
echo "# package index"
out=$(curl -s -m 15 -o /dev/null -w "%{http_code} %{time_total}" https://pypi.org/simple/requests/ 2>/dev/null); rc=$?
echo "$(date -u +%FT%TZ) https pypi.org rc=$rc $out"
echo "# probes finished $(date -u +%FT%TZ)"
} >> "$LOG" 2>&1
cat "$LOG"
