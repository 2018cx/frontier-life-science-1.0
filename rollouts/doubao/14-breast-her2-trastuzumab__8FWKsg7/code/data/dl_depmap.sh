#!/bin/sh
base="https://depmap.org/portal/api/download/file/?file_name="
for f in Model.csv CRISPRGeneEffect.csv OmicsCNGene.csv OmicsExpressionProteinCodingGenesTPMLogp1.csv PRISMRepurposing.csv; do
  echo "== $f =="
  curl -sL -m 1800 -o "$f" -w "http=%{http_code} size=%{size_download}\n" "${base}${f}"
done
