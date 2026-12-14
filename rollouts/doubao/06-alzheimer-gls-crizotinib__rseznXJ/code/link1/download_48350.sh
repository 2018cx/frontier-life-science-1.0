#!/bin/bash
cd /app/data/raw/gse48350
dl() {
  f="$1"; [ -s "$f" ] && return 0
  for a in 1 2 3 4 5; do
    curl -sL -m 300 --retry 2 -o "$f.tmp" "https://www.ebi.ac.uk/biostudies/files/E-GEOD-48350/$f" && mv "$f.tmp" "$f" && return 0
    sleep 3
  done
  echo "FAIL $f"
}
export -f dl
cat /app/analysis/link1/gse48350_files.txt | xargs -P 6 -I{} bash -c 'dl "$@"' _ {}
echo "done: $(ls *.txt 2>/dev/null | wc -l)"
