import json, glob, pandas as pd, numpy as np, re
genes=["MYH7","MYBPC3","TNNT2","TNNI3","TPM1","ACTC1","MYL2","MYL3"]
gid={"MYH7":"4625"}
def load(gene):
    rows=[]
    for fn in sorted(glob.glob(f"/app/data/clinvar/{gene}/batch_*.json")):
        d=json.load(open(fn)); res=d["result"]
        for uid in res["uids"]:
            r=res[uid]
            gc=r.get("germline_classification",{}) or {}
            traits=" | ".join(t["trait_name"] for t in gc.get("trait_set",[]))
            rows.append({"acc":r.get("accession"),"obj":r.get("obj_type"),
                "pc":r.get("protein_change",""),
                "cons":";".join(r.get("molecular_consequence_list",[])),
                "cls":gc.get("description",""),"traits":traits})
    return pd.DataFrame(rows).drop_duplicates("acc")
def simp(c):
    c=str(c).lower()
    if c.startswith("pathogenic"): return "P"
    if c.startswith("likely pathogenic"): return "LP"
    if c.startswith("likely benign"): return "LB"
    if c.startswith("benign"): return "B"
    if "conflicting" in c: return "C"
    if "uncertain" in c: return "VUS"
    return "o"
summary=[]
for g in genes:
    df=load(g); df["s"]=df.cls.map(simp)
    plp=df[df.s.isin(["P","LP"])]
    hcm=plp[plp.traits.str.lower().str.contains("hypertrophic",na=False)]
    mis=hcm.cons.str.contains("missense").sum()
    tru=hcm.cons.str.contains("frameshift|nonsense|splice").sum()
    summary.append({"gene":g,"total_records":len(df),"P":(df.s=="P").sum(),"LP":(df.s=="LP").sum(),
        "PLP":len(plp),"HCM_PLP":len(hcm),"HCM_missense":mis,"HCM_truncating_splice":tru,
        "pct_missense":round(100*mis/max(len(hcm),1),1)})
s=pd.DataFrame(summary); print(s.to_string(index=False))
print("\ntotal HCM P/LP across 8 sarcomeric genes:",s.HCM_PLP.sum())
print("MYH7 share: %.1f%%  | MYBPC3 share: %.1f%%"%(100*s.iloc[0].HCM_PLP/s.HCM_PLP.sum(),100*s.iloc[1].HCM_PLP/s.HCM_PLP.sum()))
# missense vs truncating contrast MYH7 vs MYBPC3
from scipy.stats import fisher_exact
m7=s[s.gene=="MYH7"].iloc[0]; mb=s[s.gene=="MYBPC3"].iloc[0]
tab=[[m7.HCM_missense,m7.HCM_truncating_splice],[mb.HCM_missense,mb.HCM_truncating_splice]]
print("\nMYH7 vs MYBPC3 (missense vs trunc/splice, HCM P/LP):",fisher_exact(tab))
s.to_csv("/app/data/clinvar/gene_summary.csv",index=False)
