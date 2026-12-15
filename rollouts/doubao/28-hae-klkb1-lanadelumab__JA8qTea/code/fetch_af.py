import requests, json, time, os
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
s=requests.Session(); s.mount("https://",HTTPAdapter(max_retries=Retry(total=6,backoff_factor=1.5)))
H=json.load(open("homologs.json"))
accs={g:H[g]["acc"] for g in ["F11","F12","PLG","F2","F10","PLAT","PRSS1","KLK1"]}
for g,acc in accs.items():
    dst=f"af/AF-{acc}.pdb"
    if os.path.exists(dst): print("have",g); continue
    meta=s.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}",timeout=45).json()
    url=meta[0]["pdbUrl"]; plddt=meta[0].get("meanPlddt")
    r=s.get(url,timeout=120); open(dst,"wb").write(r.content)
    print(g,acc,len(r.content),"bytes, mean pLDDT model=",plddt)
    time.sleep(0.3)
