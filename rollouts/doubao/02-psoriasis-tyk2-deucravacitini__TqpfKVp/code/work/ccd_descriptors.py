import json, urllib.request, time
comps = sorted(set(l["comp"] for e in json.load(open('/app/analysis/work/rcsb_tyk2_entries.json')) for l in e.get("ligands",[])))
def get(cid, tries=4):
    url=f"https://data.rcsb.org/rest/v1/core/chemcomp/{cid}"
    for i in range(tries):
        try:
            req=urllib.request.Request(url, headers={"User-Agent":"Mozilla/5.0"})
            with urllib.request.urlopen(req,timeout=40) as r: return json.load(r)
        except Exception as ex:
            last=ex; time.sleep(1.5*(i+1))
    raise last
out={}
for c in comps:
    try:
        d=get(c)
        desc=d.get("rcsb_chem_comp_descriptor",{}) or {}
        out[c]={"name":d["chem_comp"].get("name"),"formula":d["chem_comp"].get("formula"),
                "inchikey":desc.get("InChIKey"),"smiles":desc.get("SMILES"),"inchi":desc.get("InChI")}
    except Exception as ex:
        out[c]={"error":repr(ex)}
    print(c, out[c].get("formula"), out[c].get("inchikey"), (out[c].get("name") or "")[:70])
json.dump(out, open('/app/analysis/work/ccd_descriptors.json','w'), indent=1)
