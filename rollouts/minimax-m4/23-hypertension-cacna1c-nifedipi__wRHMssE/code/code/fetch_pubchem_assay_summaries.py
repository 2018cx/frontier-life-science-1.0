#!/usr/bin/env python3
"""Fetch PubChem PUG-REST assay summaries in bounded batches."""
import json, subprocess, time, pathlib, sys
root=pathlib.Path('/app/analysis/data/pubchem_assay_summaries')
root.mkdir(parents=True,exist_ok=True)
aids=[int(x) for x in open('/app/analysis/data/pubchem_4485_aids.txt').read().split()]
batch_size=50
for start in range(0,len(aids),batch_size):
    batch=aids[start:start+batch_size]
    out=root/f'aids_{batch[0]}_{batch[-1]}.json'
    if out.exists() and out.stat().st_size>100:
        continue
    url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,batch))+'/summary/JSON'
    for attempt in range(6):
        r=subprocess.run(['/app/analysis/code/curl_doh.sh','--max-time','180','--retry','2',url,'-o',str(out)])
        try:
            x=json.load(open(out))
            if 'AssaySummaries' in x:
                break
        except Exception:
            pass
        time.sleep(2+attempt*2)
    else:
        print('FAILED',batch[0],batch[-1],flush=True); sys.exit(1)
    print(start+len(batch),'/',len(aids),out.name,flush=True)
    time.sleep(.25)
