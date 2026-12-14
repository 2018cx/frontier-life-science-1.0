#!/bin/bash
cd /app/data/raw/gse84422_a33
dl() {
  f="$1"
  for attempt in 1 2 3 4; do
    if [ -s "$f" ]; then return 0; fi
    curl -sL -m 180 -o "$f.tmp" "https://www.ebi.ac.uk/biostudies/files/E-GEOD-84422/$f" && mv "$f.tmp" "$f" && return 0
    sleep 2
  done
  echo "FAILED $f"
}
export -f dl
cat /app/analysis/link1/a33_files.txt | xargs -P 12 -n 1 -I{} bash -c 'dl "$@"' _ {}
echo "downloaded: $(ls *.txt 2>/dev/null | wc -l)"
