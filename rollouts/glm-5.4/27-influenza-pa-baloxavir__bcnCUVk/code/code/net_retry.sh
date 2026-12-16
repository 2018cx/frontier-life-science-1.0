#!/bin/sh
# Probe external HTTPS reachability through the configured egress proxy.
i=0
while [ $i -lt 120 ]; do
  i=$((i+1))
  ts=$(date -u +%Y-%m-%dT%H:%M:%SZ)
  code=$(curl -sS -m 10 -o /dev/null -w "%{http_code}" https://rest.uniprot.org/uniprotkb/P03433.fasta 2>/dev/null)
  echo "$ts attempt=$i uniprot_http=$code" >> /app/analysis/logs/net_retry.log
  if [ "$code" = "200" ]; then echo "$ts UP" >> /app/analysis/logs/net_retry.log; exit 0; fi
  sleep 20
done
