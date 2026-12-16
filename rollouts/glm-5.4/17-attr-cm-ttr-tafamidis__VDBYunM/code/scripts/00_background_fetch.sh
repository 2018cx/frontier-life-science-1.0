#!/bin/sh
# Patient sequential fetcher used while outbound connectivity is intermittent.
# Each item is skipped once a non-empty file exists. Re-run safe.
D=/app/data/raw
fetch() { # url outfile
  if [ -s "$2" ]; then return 0; fi
  curl -s -m 60 --retry 1 -o "$2" "$1" || true
  [ -s "$2" ] && echo "ok $2 $(wc -c < "$2")" || echo "MISS $2"
  sleep 2
}
for round in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20; do
  echo "== round $round $(date -u +%H:%M:%S)"
  for p in 3TCT 9S94 9S95 8YQD 6E6Z 6E72 6E74 6E77 4HIS 6FFT 8AWW; do
    fetch "https://files.rcsb.org/download/$p.pdb" "$D/pdb/$p.pdb"
  done
  fetch "https://storage.googleapis.com/adult-gtex/annotations/v8/mysql-and-tds/GTEx_Analysis_2017-06-05_v8_Annotations_SampleAttributesDD.tsv" "$D/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDD.tsv"
  fetch "https://storage.googleapis.com/adult-gtex/annotations/v8/mysql-and-tds/GTEx_Analysis_2017-06-05_v8_Annotations_SubjectPhenotypesDD.tsv" "$D/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDD.tsv"
  fetch "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD082501/files?page=0&pageSize=100" "$D/pride/PXD082501_files.json"
  fetch "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD058715/files?page=0&pageSize=100" "$D/pride/PXD058715_files.json"
  fetch "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD047125/files?page=0&pageSize=100" "$D/pride/PXD047125_files.json"
  fetch "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD071928/files?page=0&pageSize=100" "$D/pride/PXD071928_files.json"
  # ClinVar: 20 records per request into per-batch files
  if [ ! -s "$D/clinvar/done.flag" ]; then
    i=0
    for batch in $(seq 0 20 480); do
      ids=$(sed -n "$((batch+1)),$((batch+20))p" "$D/clinvar/ids.txt" | paste -sd, -)
      fetch "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&isvariantobject=false&id=$ids" "$D/clinvar/batch_$batch.xml"
      grep -q "<VariationArchive " "$D/clinvar/batch_$batch.xml" 2>/dev/null || : > "$D/clinvar/batch_$batch.xml"
    done
    n=$(cat "$D"/clinvar/batch_*.xml 2>/dev/null | grep -c "<VariationArchive ")
    echo "clinvar archives so far: $n"
    [ "$n" -ge 495 ] && touch "$D/clinvar/done.flag"
  fi
  [ -s "$D/pdb/3TCT.pdb" ] && [ -s "$D/clinvar/done.flag" ] && [ -s "$D/pride/PXD082501_files.json" ] && [ -s "$D/gtex/GTEx_Analysis_2017-06-05_v8_Annotations_SampleAttributesDD.tsv" ] && break
  sleep 45
done
echo "== finished $(date -u +%H:%M:%S)"
