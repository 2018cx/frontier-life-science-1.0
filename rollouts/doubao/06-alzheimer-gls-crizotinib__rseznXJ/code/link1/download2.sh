#!/bin/bash
cd /app/data/raw/gse84422_a33
dl() {
  f="$1"
  [ -s "$f" ] && return 0
  for attempt in 1 2 3 4 5; do
    curl -sL -m 300 --retry 2 -o "$f.tmp" "https://www.ebi.ac.uk/biostudies/files/E-GEOD-84422/$f" && mv "$f.tmp" "$f" && return 0
    sleep 3
  done
  echo "STILL FAILED $f"
}
export -f dl
cat /app/analysis/link1/a33_files.txt | xargs -P 4 -I{} bash -c 'dl "$@"' _ {}
echo "downloaded: $(ls *.txt 2>/dev/null | wc -l)"
