#!/bin/sh
base=https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments
./fetch.sh "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip" raw/gwas_assoc_full.zip
for e in E-GEOD-63142 E-GEOD-52778 E-GEOD-13396 E-GEOD-75011 E-MTAB-4660 E-MTAB-1027 E-MTAB-6738 E-MTAB-7745 E-MTAB-7962 E-MTAB-5690 E-MTAB-6937 E-MTAB-7406; do
  grep -oE 'href="[^"]+"' /tmp/dir_$e.html | sed 's/href=//;s/"//g' | grep -E 'normalized-expressions.tsv(.undecorated)?$|raw-counts.tsv(.undecorated)?$|tpms.tsv(.undecorated)?$|condensed-sdrf.tsv$|configuration.xml$' | while read f; do
    [ -s raw/atlas/$e/$f ] || ./fetch.sh "$base/$e/$f" "raw/atlas/$e/$f"
  done
done
echo DRIVER_DONE
