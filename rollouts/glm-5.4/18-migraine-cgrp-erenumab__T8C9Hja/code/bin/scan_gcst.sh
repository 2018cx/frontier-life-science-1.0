#!/bin/sh
# scan_gcst.sh GCSTxxxx RANGE_DIR : fetch the study's yaml metadata from the GWAS Catalog summary-statistics FTP
g="$1"; r="$2"
H=ftp.ebi.ac.uk; U="https://$H/pub/databases/gwas/summary_statistics/$r/$g"
get() { # get URL OUT : retry until non-empty (the egress path drops ~half of new connections)
  i=0; while [ $i -lt 8 ]; do
    curl -s -m 60 --noproxy '*' --resolve $H:443:193.62.193.165 -o "$2" "$1"; [ -s "$2" ] && return 0; i=$((i+1)); sleep 1
  done; return 1; }
L=/tmp/lst/$g.html
get "$U/" "$L" || { echo "$g NOLIST" >> /tmp/scan_err.log; exit 0; }
y=$(grep -o 'href="[^"]*\.yaml"' "$L" | head -1 | sed 's/href="//;s/"//')
[ -z "$y" ] && { echo "$g NOYAML" >> /tmp/scan_err.log; exit 0; }
get "$U/$y" /tmp/yamls/$g.yaml || { echo "$g NOYAMLDL" >> /tmp/scan_err.log; exit 0; }
if grep -qi "migraine" /tmp/yamls/$g.yaml; then echo "$g $r $y $(grep -i 'migraine' /tmp/yamls/$g.yaml | head -2 | tr '\n' ' ' | cut -c1-160)" >> /tmp/migraine_hits.txt; fi
