#!/bin/sh
cd /app/data/raw/gdc
python3 - <<'PY'
import json
ids=[h["file_id"] for h in json.load(open("expr_files.json"))]
for i in range(0,len(ids),150):
    json.dump({"ids":ids[i:i+150]},open(f"batch_{i//150:02d}.json","w"))
print(len(ids))
PY
for b in batch_*.json; do
  curl -s -X POST -H "Content-Type: application/json" -d @$b "https://api.gdc.cancer.gov/data" -o $b.tgz && echo "$b done $(date +%T)" || echo "$b FAILED"
done
echo ALLDONE
