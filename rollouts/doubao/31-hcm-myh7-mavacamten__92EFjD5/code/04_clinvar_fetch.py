import requests, time, json, os, sys
S=requests.Session()
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
def get(params, tries=8):
    for t in range(tries):
        try:
            r=S.get(E+"/esearch.fcgi" if "term" in params else E+"/esummary.fcgi",
                     params=params, timeout=90)
            if r.status_code==200 and r.content: return r.json()
        except Exception as e:
            print("retry",t,type(e).__name__)
        time.sleep(min(45,3*2**t))
    raise RuntimeError("NCBI fetch failed")
for gene in sys.argv[1:]:
    os.makedirs(f"/app/data/clinvar/{gene}",exist_ok=True)
    r=get({"db":"clinvar","term":f"{gene}[gene]","retmax":9000,"retmode":"json"})
    ids=r["esearchresult"]["idlist"]; print(gene,"ids:",len(ids))
    json.dump(ids,open(f"/app/data/clinvar/{gene}/ids.json","w"))
    have=len([f for f in os.listdir(f"/app/data/clinvar/{gene}") if f.startswith("batch_")])
    for b,i in enumerate(range(0,len(ids),200)):
        if b < have: continue
        j=get({"db":"clinvar","id":",".join(ids[i:i+200]),"retmode":"json"})
        json.dump(j,open(f"/app/data/clinvar/{gene}/batch_{b:03d}.json","w"))
        time.sleep(0.4)
    print(gene,"done")
