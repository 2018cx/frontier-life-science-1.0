import requests, time
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
s=requests.Session()
retry=Retry(total=6,backoff_factor=1.5,status_forcelist=[429,500,502,503,504])
s.mount("https://",HTTPAdapter(max_retries=retry))
ids=['10KZ','10LR','10MV','10MW','10QS','2ANW','2ANY','4OGX','4OGY','5F8T','5F8X','5F8Z','5TJX','6I44','6O1G','6O1S','6T7P','7N7X','7QOX','8A3Q','8FGX','9VWT']
def get(u):
    for i in range(5):
        try: return s.get(u,timeout=45).json()
        except Exception as ex:
            time.sleep(2*(i+1)); last=ex
    raise last
for pid in ids:
    e=get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}")
    title=e.get("struct",{}).get("title","")
    res=e.get("rcsb_entry_info",{}).get("resolution_combined")
    entids=e.get("rcsb_entry_container_identifiers",{}).get("polymer_entity_ids",[])
    descs=[]
    for eid in entids:
        ent=get(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{eid}")
        d=ent.get("rcsb_polymer_entity",{}).get("pdbx_description","?")
        org=ent.get("rcsb_entity_source_organism",[])
        oname=org[0].get("ncbi_scientific_name","") if org else ""
        chains=ent.get("rcsb_polymer_entity_container_identifiers",{}).get("auth_asym_ids",[])
        descs.append(f"{d} [{oname}] chains={chains}")
        time.sleep(0.05)
    print(pid, res, "|", title)
    for x in descs: print("    -",x)
    time.sleep(0.1)
