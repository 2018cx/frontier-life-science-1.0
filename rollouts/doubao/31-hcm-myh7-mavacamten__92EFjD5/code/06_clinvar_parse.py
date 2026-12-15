import json, glob, re, collections, pandas as pd
GENE="MYH7"; GENEID="4625"
rows=[]
for fn in sorted(glob.glob(f"/app/data/clinvar/{GENE}/batch_*.json")):
    d=json.load(open(fn)); res=d["result"]
    for uid in res["uids"]:
        r=res[uid]
        genes=[g["symbol"] for g in r.get("genes",[])]
        gids=[g["geneid"] for g in r.get("genes",[])]
        if GENEID not in gids: continue
        gc=r.get("germline_classification",{}) or {}
        traits=[t["trait_name"] for t in gc.get("trait_set",[])]
        locs=r.get("variation_set",[{}])[0].get("variation_loc",[])
        g38=next((l for l in locs if l.get("assembly_name")=="GRCh38"),{})
        rows.append({
            "acc":r.get("accession"),"obj_type":r.get("obj_type"),
            "protein_change":r.get("protein_change",""),
            "consequence":";".join(r.get("molecular_consequence_list",[])),
            "classification":gc.get("description",""),
            "review":gc.get("review_status",""),
            "traits":" | ".join(traits),
            "grch38_start":g38.get("start",""),"grch38_stop":g38.get("stop",""),
            "title":r.get("title",""),
        })
df=pd.DataFrame(rows).drop_duplicates("acc")
df.to_csv("/app/data/clinvar/MYH7_parsed.csv",index=False)
print("total MYH7 VCV records:",len(df))
def simp(c):
    c=c.lower()
    if "likely pathogenic" in c and "likely pathogenic" not in c.replace("likely pathogenic",""): pass
    if c.startswith("pathogenic") or c=="pathogenic": return "Pathogenic"
    if c.startswith("likely pathogenic"): return "Likely pathogenic"
    if "uncertain" in c: return "VUS"
    if c.startswith("likely benign"): return "Likely benign"
    if c.startswith("benign"): return "Benign"
    if "conflicting" in c: return "Conflicting"
    if not c: return "(none)"
    return "other: "+c
df["cls"]=df.classification.map(simp)
print("\n-- classification counts --")
print(df.cls.value_counts().to_string())
print("\n-- review status (P/LP subset) --")
plp=df[df.cls.isin(["Pathogenic","Likely pathogenic"])]
print(plp.review.value_counts().to_string())
print("\n-- consequence counts (P/LP) --")
print(plp.consequence.value_counts().head(15).to_string())
print("\n-- trait groups (P/LP) --")
def trait_group(t):
    tl=t.lower()
    if "hypertrophic" in tl: return "HCM"
    if "dilated" in tl: return "DCM"
    if "noncompaction" in tl: return "LVNC"
    if "myosin storage" in tl or "storage" in tl: return "Myosin storage"
    if "restrictive" in tl: return "RCM"
    if "not provided" in tl or tl=="": return "unspecified"
    return "other"
plp=plp.assign(trait_group=plp.traits.map(trait_group))
print(plp.trait_group.value_counts().to_string())
print("\n-- HCM P/LP consequence breakdown --")
hcm=plp[plp.trait_group=="HCM"]
print(hcm.consequence.value_counts().head(12).to_string())
print("\nHCM P/LP n =",len(hcm),"| missense n =",hcm.consequence.str.contains("missense").sum(),
      "| truncating(frameshift/nonsense/splice) n =",hcm.consequence.str.contains("frameshift|nonsense|splice").sum())
# residue mapping for missense P/LP vs B/LB
def resnum(pc):
    m=re.search(r"[A-Za-z*]?(\d+)",pc)
    return int(m.group(1)) if m else None
df["res"]=df.protein_change.map(resnum)
mis=df[df.consequence.str.contains("missense",na=False)].copy()
mis_plp=mis[mis.cls.isin(["Pathogenic","Likely pathogenic"])]
mis_b=mis[mis.cls.isin(["Benign","Likely benign"])]
print("\nmissense P/LP:",len(mis_plp)," missense B/LB:",len(mis_b))
motor=lambda r: (r>=85 and r<=778) if pd.notna(r) else False
print("P/LP missense in motor domain(85-778):",mis_plp.res.map(motor).sum(),"/",mis_plp.res.notna().sum())
print("B/LB missense in motor domain:",mis_b.res.map(motor).sum(),"/",mis_b.res.notna().sum())
print("\n-- top P/LP missense hotspot residues --")
print(mis_plp.res.astype("Int64").value_counts().head(15).to_string())
