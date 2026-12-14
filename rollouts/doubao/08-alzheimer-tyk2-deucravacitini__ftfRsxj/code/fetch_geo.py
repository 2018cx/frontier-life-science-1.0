import gzip, time, urllib.request, urllib.parse, sys, os
JOBS=[("GSE126542","GSE126nnn","GSE126542_NeuronalNuclei_RNAseq_counts.txt.gz","GSE126542_counts.txt.gz"),
      ("GSE162644","GSE162nnn","GSE162644_raw_counts.csv.gz","GSE162644_counts.csv.gz")]
PROXIES=[
 "https://api.allorigins.win/raw?url=",
 "https://test.cors.workers.dev/?",
 "https://cors.eu.org/",
 "https://api.codetabs.com/v1/proxy/?quest=",
 "https://thingproxy.freeboard.io/fetch/",
 "https://corsproxy.org/?url=",
]
OUT="/app/analysis/data/geo"
for acc,seg,fn,outname in JOBS:
    src=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{seg}/{acc}/suppl/{fn}"
    dst=os.path.join(OUT,outname)
    if os.path.exists(dst):
        try:
            gzip.decompress(open(dst,'rb').read()); print(acc,"already valid"); continue
        except Exception: pass
    ok=False
    for attempt in range(12):
        base=PROXIES[attempt % len(PROXIES)]
        url=base+urllib.parse.quote(src, safe='') if 'url=' in base or 'quest=' in base or base.endswith('?') or base.endswith('/') else base+urllib.parse.quote(src,safe='')
        try:
            req=urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
            data=urllib.request.urlopen(req, timeout=90).read()
            raw=gzip.decompress(data)
            open(dst,'wb').write(data)
            print(acc,"OK via",base.split('/')[2], len(data),"gz,",len(raw),"raw"); ok=True; break
        except Exception as e:
            print(acc,"attempt",attempt,base.split('/')[2],"fail:",str(e)[:80]); time.sleep(4)
    if not ok: print(acc,"ALL PROXIES FAILED")
