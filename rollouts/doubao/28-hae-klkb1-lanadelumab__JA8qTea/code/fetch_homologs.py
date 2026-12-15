import requests, json, time, os
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
s=requests.Session()
s.mount("https://",HTTPAdapter(max_retries=Retry(total=8,backoff_factor=2,status_forcelist=[429,500,502,503,504])))
genes=["KLKB1","F12","F11","F2","F10","F9","F7","PLG","PLAT","PLAU","PROC","PROB",
       "PRSS1","PRSS2","PRSS3","KLK1","KLK2","KLK3","ELANE","CTSG","CMA1","TPSAB1",
       "HGFAC","C1R","C1S","MASP2"]
out=json.load(open("homologs.json")) if os.path.exists("homologs.json") else {}
for g in genes:
    if g in out: continue
    q=f'gene:{g} AND organism_id:9606 AND reviewed:true'
    last=None
    for attempt in range(6):
        try:
            r=s.get("https://rest.uniprot.org/uniprotkb/search",
                    params={"query":q,"fields":"accession,gene_names,protein_name,length,sequence,ft_domain","format":"json","size":3},timeout=60)
            data=r.json().get("results",[]); break
        except Exception as e:
            last=e; time.sleep(3+2*attempt)
    else:
        print("FAIL",g,last); continue
    if not data: print("MISS",g); continue
    pick=None
    for e in data:
        names=[x.get("geneName",{}).get("value") for x in e.get("genes",[])]
        if g in names: pick=e; break
    e=pick or data[0]
    pd=e["proteinDescription"]
    pname=(pd.get("recommendedName") or pd.get("submissionNames",[{}])[0])["fullName"]["value"]
    doms=[(ft["location"]["start"]["value"],ft["location"]["end"]["value"],ft.get("description",""))
          for ft in e.get("features",[]) if ft.get("type")=="Domain"]
    out[g]={"acc":e["primaryAccession"],"name":pname,"len":e["sequence"]["length"],
            "seq":e["sequence"]["value"],"domains":doms}
    print(g,e["primaryAccession"],e["sequence"]["length"],pname[:55]); json.dump(out,open("homologs.json","w"))
    time.sleep(0.3)
json.dump(out,open("homologs.json","w"),indent=1)
print("saved",len(out))
