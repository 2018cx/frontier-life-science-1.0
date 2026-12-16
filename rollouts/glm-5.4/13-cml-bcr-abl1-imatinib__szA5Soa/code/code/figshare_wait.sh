#!/bin/sh
# Poll figshare every 90 s (default curl UA); when the WAF challenge clears, download the DepMap files sequentially.
cd /app/data/raw/depmap
n=0
while [ $n -lt 40 ]; do
  code=$(curl -s -o /dev/null -m 30 -r 0-999 -w "%{http_code}" "https://plus.figshare.com/ndownloader/files/51065297")
  echo "$(date -u +%H:%M:%S) probe http=$code" 
  if [ "$code" = "206" ] || [ "$code" = "200" ]; then
    for pair in "51065297 Model.csv" "51065693 OmicsFusionFiltered.csv" "51064667 CRISPRGeneEffect.csv"; do
      set -- $pair
      curl -sL --retry 3 -C - -o "$2" "https://plus.figshare.com/ndownloader/files/$1" && echo "done $2 $(stat -c %s "$2")" || echo "FAIL $2"
    done
    break
  fi
  n=$((n+1)); sleep 90
done
echo WAITLOOP_END
