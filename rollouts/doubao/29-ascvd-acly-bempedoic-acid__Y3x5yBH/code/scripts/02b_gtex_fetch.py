import json, time, requests
BASE="https://gtexportal.org/api/v2"
GENES={"ACLY":"ENSG00000131473.16","HMGCR":"ENSG00000113161.15","ALB":"ENSG00000163631.16","SLC27A5":"ENSG00000083807.9"}

def get_all(path, params, tries=3):
    params=dict(params); params["itemsPerPage"]=1000; page=0; rows=[]
    while True:
        params["page"]=page
        d=None
        for t in range(tries):
            try:
                r=requests.get(BASE+path, params=params, timeout=120)
                d=r.json(); break
            except Exception as e:
                time.sleep(2)
        if d is None or "data" not in d:
            print("ERR", path, params, str(d)[:200]); break
        rows.extend(d["data"])
        npages=d.get("paging_info",{}).get("numberOfPages",1)
        if page+1>=npages: break
        page+=1; time.sleep(0.4)
    return rows

for sym,gid in GENES.items():
    if sym=="SLC27A5":
        rows=get_all("/expression/medianGeneExpression",{"gencodeId":gid,"datasetId":"gtex_v10"})
        json.dump(rows, open(f"data/gtex_v10_median_expr_{sym}.json","w"))
        print(sym,"expr tissues",len(rows)); continue
    e1=get_all("/association/singleTissueEqtl",{"gencodeId":gid,"tissueSiteDetailId":"Liver","datasetId":"gtex_v10"})
    json.dump(e1, open(f"data/gtex_v10_liver_eqtl_{sym}.json","w"))
    e2=get_all("/association/independentEqtl",{"gencodeId":gid,"tissueSiteDetailId":"Liver","datasetId":"gtex_v10"})
    json.dump(e2, open(f"data/gtex_v10_liver_indep_eqtl_{sym}.json","w"))
    e3=get_all("/expression/medianGeneExpression",{"gencodeId":gid,"datasetId":"gtex_v10"})
    json.dump(e3, open(f"data/gtex_v10_median_expr_{sym}.json","w"))
    print(sym,"cis rows",len(e1),"indep",len(e2),"expr tissues",len(e3))
    if e1: print("  fields:", sorted(e1[0].keys()))
    for r in e2[:5]: print("  indep:", r.get("variantId"), r.get("pValue"), r.get("slope"), r.get("slopeSe"))
    time.sleep(0.5)
