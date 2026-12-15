import json, requests, collections, time
BASE="https://gtexportal.org/api/v2"
def get_all(path, params):
    params=dict(params); params["itemsPerPage"]=1000; page=0; rows=[]
    while True:
        params["page"]=page
        d=requests.get(BASE+path, params=params, timeout=120).json()
        if "data" not in d: print("ERR",str(d)[:150]); break
        rows.extend(d["data"])
        if page+1>=d.get("paging_info",{}).get("numberOfPages",1): break
        page+=1; time.sleep(0.3)
    return rows
for sym,gid in [("ACLY","ENSG00000131473.16"),("ALB","ENSG00000163631.16"),("HMGCR","ENSG00000113161.15")]:
    rows=get_all("/association/singleTissueEqtl",{"gencodeId":gid,"datasetId":"gtex_v8"})
    c=collections.Counter(r["tissueSiteDetailId"] for r in rows)
    print(sym,"total significant pairs:",len(rows),"tissues:",len(c))
    print("  Liver pairs:",c.get("Liver",0), "| top:", c.most_common(6))
    ind=get_all("/association/independentEqtl",{"gencodeId":gid,"datasetId":"gtex_v8"})
    cl=collections.Counter(r["tissueSiteDetailId"] for r in ind)
    print("  independent eQTLs:",len(ind),"liver:",cl.get("Liver",0),"| fields:", sorted(ind[0].keys()) if ind else None)
    json.dump(rows, open(f"data/gtex_v8_alltiss_eqtl_{sym}.json","w"))
    json.dump(ind, open(f"data/gtex_v8_alltiss_indep_{sym}.json","w"))
    time.sleep(0.5)
