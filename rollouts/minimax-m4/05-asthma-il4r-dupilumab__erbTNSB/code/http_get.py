#!/usr/bin/env python3
"""Download a URL through the gateway DNS patch, with retries and optional streaming."""
import sys, pathlib, time
sys.path.insert(0, '/app/analysis')
from net_dns import install
install()
import requests
url=sys.argv[1]
out=sys.argv[2] if len(sys.argv)>2 else None
last=None
for attempt in range(8):
    try:
        with requests.get(url,timeout=300,allow_redirects=True,stream=bool(out),headers={'User-Agent':'IL4R-evidence-analysis/1.0'}) as r:
            print(r.status_code, r.headers.get('content-length'), r.url, r.headers.get('content-type'))
            if out:
                p=pathlib.Path(out); p.parent.mkdir(parents=True,exist_ok=True)
                n=0
                with open(p,'wb') as f:
                    for chunk in r.iter_content(1024*1024):
                        if chunk: f.write(chunk); n+=len(chunk)
                print('saved',p,n)
            else:
                print(r.text)
        break
    except Exception as e:
        last=e
        print('attempt',attempt+1,'failed',type(e).__name__,str(e)[:200],file=sys.stderr)
        time.sleep(2+attempt*2)
else:
    raise SystemExit(last)
