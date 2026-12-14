import gzip, time, urllib.request, urllib.parse, os
JOBS=[
 ("GSE262nnn","GSE262211","GSE262211_q3_normalized_counts_NOD.txt.gz","GSE262211_NOD_q3.txt.gz"),
 ("GSE262nnn","GSE262211","GSE262211_Rawcounts_NOD.txt.gz","GSE262211_NOD_raw.txt.gz"),
 ("GSE146nnn","GSE146102","GSE146102_Table_Normalized_counts_RN19132_AEC.txt.gz","GSE146102_AEC.txt.gz"),
 ("GSE146nnn","GSE146103","GSE146103_Table_Normalized_counts_RN19132_NPh.txt.gz","GSE146103_NPh.txt.gz"),
]
PROXIES=["https://api.allorigins.win/raw?url=","https://cors.eu.org/","https://test.cors.workers.dev/?",
         "https://api.codetabs.com/v1/proxy/?quest=","https://thingproxy.freeboard.io/fetch/"]
OUT="/app/analysis/data/geo"
for seg,acc,fn,outname in JOBS:
    dst=os.path.join(OUT,outname)
    if os.path.exists(dst):
        try: gzip.decompress(open(dst,'rb').read()); print(acc,outname,"already valid"); continue
        except Exception: pass
    src=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{seg}/{acc}/suppl/{fn}"
    ok=False
    for attempt in range(15):
        base=PROXIES[attempt%len(PROXIES)]
        url=base+urllib.parse.quote(src,safe='')
        try:
            req=urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
            data=urllib.request.urlopen(req,timeout=120).read()
            raw=gzip.decompress(data)
            open(dst,'wb').write(data)
            print(acc,outname,"OK via",base.split('/')[2],len(data),"gz"); ok=True; break
        except Exception as e:
            print(acc,"attempt",attempt,base.split('/')[2],"fail:",str(e)[:70]); time.sleep(3)
    if not ok: print(acc,outname,"FAILED")
