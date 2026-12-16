#!/bin/sh
set -eu
base='https://ndownloader.figshare.com/files'
fetch() {
  id="$1"
  name="$2"
  curl -sS -L --retry 5 --retry-delay 2 -C - --doh-url https://1.1.1.1/dns-query "$base/$id" -o "/app/data/depmap/$name"
}
fetch 51064667 CRISPRGeneEffect.csv &
fetch 51065489 OmicsExpressionProteinCodingGenesTPMLogp1.csv &
fetch 51065747 OmicsSomaticMutationsMatrixDamaging.csv &
fetch 51065321 OmicsAbsoluteCNSegmentsProfile.csv &
wait
