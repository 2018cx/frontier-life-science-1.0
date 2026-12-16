#!/bin/sh
# DepMap Public 24Q4 (figshare article 27993248). Downloads via ndownloader, with md5 check.
cd /app/data/raw/depmap
for pair in "51065297 Model.csv" "51064916 CRISPRInferredCommonEssentials.csv" "51063566 AchillesNonessentialControls.csv" "51063560 AchillesCommonEssentialControls.csv" "51065762 PortalCompounds.csv" "51065795 README.txt" "51065732 OmicsSomaticMutations.csv" "51064667 CRISPRGeneEffect.csv" "51065489 OmicsExpressionProteinCodingGenesTPMLogp1.csv"; do
  set -- $pair
  if [ ! -s "$2" ]; then
    curl -sL -o "$2.part" "https://ndownloader.figshare.com/files/$1" && mv "$2.part" "$2"
  fi
  echo "$2 $(wc -c < "$2") bytes md5=$(md5sum "$2" | cut -d' ' -f1)"
done
echo ALLDONE
