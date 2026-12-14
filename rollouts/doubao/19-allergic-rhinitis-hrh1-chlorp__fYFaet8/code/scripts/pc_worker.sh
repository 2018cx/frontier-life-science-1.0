#!/bin/sh
idx=$1; s=$2; e=$3
URL="https://storage.googleapis.com/pubchem/BigQuery/aid_sid_cid_acname_acvalue_aidname.txt"
OUT=/app/analysis/data/pc_scan
curl -s --retry 3 -r "${s}-${e}" "$URL" | awk -F'|' -v outc="$OUT/cid2725.$idx" -v outh="$OUT/h1.$idx" '
/^[0-9]/ {
  if ($3==2725) print > outc
  low=tolower($6)
  if (low ~ /histamine h1|hrh1|h1 receptor|h1r /) print > outh
}'
