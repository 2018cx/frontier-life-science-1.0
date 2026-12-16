#!/usr/bin/env python3
import requests,sys,time
from netutil import get
url,out=sys.argv[1:3]
for attempt in range(8):
    try:
        with requests.get(url,stream=True,timeout=(20,120)) as r:
            r.raise_for_status(); n=0
            with open(out,'wb') as f:
                for chunk in r.iter_content(1<<20):
                    if chunk: f.write(chunk); n+=len(chunk)
            print(url,'bytes',n,'attempt',attempt+1); sys.exit(0)
    except Exception as e:
        print('retry',attempt+1,repr(e),flush=True); time.sleep(2*(attempt+1))
raise SystemExit('download failed')
