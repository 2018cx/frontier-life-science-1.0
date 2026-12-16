#!/usr/bin/env python3
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import net
import requests

aids = json.load(open(sys.argv[1]))['InformationList']['Information'][0]['AID']
outdir = Path(sys.argv[2]); outdir.mkdir(parents=True, exist_ok=True)
s = requests.Session()
for i in range(0, len(aids), 100):
    batch = aids[i:i+100]
    path = outdir / f"summary_{i//100:03d}.json"
    if path.exists():
        continue
    url = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/' + ','.join(map(str,batch)) + '/summary/JSON'
    for attempt in range(6):
        try:
            r=s.get(url,timeout=180); r.raise_for_status(); path.write_bytes(r.content); break
        except Exception as e:
            print('retry', i, attempt, repr(e), flush=True); time.sleep(2**attempt)
    else: raise SystemExit(f'failed batch {i}')
    print(i, len(batch), path.stat().st_size, flush=True)
