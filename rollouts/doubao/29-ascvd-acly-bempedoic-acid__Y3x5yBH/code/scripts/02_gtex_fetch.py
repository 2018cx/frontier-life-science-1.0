import json, time, requests
BASE="https://gtexportal.org/api/v2"
GENES={"ACLY":"ENSG00000131473.16","HMGCR":"ENSG00000113161.17","ALB":"ENSG00000163631.17","SLC27A5":"ENSG00000083807.14"}

def get_all(path, params):
    params=dict(params); params["itemsPerPage"]=1000; page=0; rows=[]
    while True:
        params["page"]=page
        r=requests.get(BASE+path, params=params, timeout=120)
        d=r.json()
        if "data" not in d:
            print("ERR", path, params, str(d)[:200]); break
        rows.extend(d["data"])
        npages=d.get("paging_info",{}).get("numberOfPages",1)
        if page+1>=npages: break
        page+=1; time.sleep(0.3)
    return rows

# 1. liver single-tissue eQTL (all cis SNPs)
for sym,gid in GENES.items():
    if sym=="SLC27A5": continue
    rows=get_all("/association/singleTissueEqtl",
                 {"gencodeId":gid,"tissueSiteDetailId":"Liver","datasetId":"gtex_v10"})
    json.dump(rows, open(f"data/gtex_v10_liver_eqtl_{sym}.json","w"))
    print(sym, "liver cis-eQTL rows:", len(rows))
    if rows: print("  fields:", sorted(rows[0].keys()))
    time.sleep(0.5)

# 2. independent (conditional) liver eQTLs
for sym,gid in GENES.items():
    if sym=="SLC27A5": continue
    rows=get_all("/association/independentEqtl",
                 {"gencodeId":gid,"tissueSiteDetailId":"Liver","datasetId":"gtex_v10"})
    json.dump(rows, open(f"data/gtex_v10_liver_indep_eqtl_{sym}.json","w"))
    print(sym, "independent liver eQTLs:", len(rows))
    for r in rows[:6]:
        print("   ", r.get("variantId"), "p=",r.get("pValue"),"slope=",r.get("slope"),"se=",r.get("slopeSe"))
    time.sleep(0.5)

# 3. median expression across all tissues
for sym,gid in GENES.items():
    rows=get_all("/expression/medianGeneExpression",
                 {"gencodeId":gid,"datasetId":"gtex_v10"})
    json.dump(rows, open(f"data/gtex_v10_median_expr_{sym}.json","w"))
    print(sym, "tissues with expression:", len(rows))
    time.sleep(0.3)
