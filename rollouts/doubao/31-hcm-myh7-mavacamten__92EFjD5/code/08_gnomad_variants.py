import json, glob, time, requests, pandas as pd, re, os
spdi={}
for fn in sorted(glob.glob("/app/data/clinvar/MYH7/batch_*.json")):
    d=json.load(open(fn)); res=d["result"]
    for uid in res["uids"]:
        r=res[uid]
        spdi[r["accession"]]=r.get("variation_set",[{}])[0].get("canonical_spdi","")
df=pd.read_csv("/app/data/clinvar/MYH7_parsed.csv")
def simp(c):
    c=str(c).lower()
    if c.startswith("pathogenic"): return "Pathogenic"
    if c.startswith("likely pathogenic"): return "Likely pathogenic"
    if "uncertain" in c: return "VUS"
    if c.startswith("likely benign"): return "Likely benign"
    if c.startswith("benign"): return "Benign"
    if "conflicting" in c: return "Conflicting"
    return "other"
df["cls"]=df.classification.map(simp); df["spdi"]=df.acc.map(spdi)
mis=df[df.consequence.fillna("").str.contains("missense")].copy()
def gnomad_id(s):
    m=re.match(r"NC_000014\.9:(\d+):([ACGT]+):([ACGT]+)$",str(s))
    if not m: return None
    pos,ref,alt=int(m.group(1)),m.group(2),m.group(3)
    return f"14-{pos+1}-{ref}-{alt}" if len(ref)==1 and len(alt)==1 else None
mis["gid"]=mis.spdi.map(gnomad_id)
sel=mis[mis.cls.isin(["Pathogenic","Likely pathogenic","Benign","Likely benign","Conflicting"]) & mis.gid.notna()]
print("missense SNVs to query:",len(sel),"| unmappable:",mis.gid.isna().sum())
cache="/app/data/gnomad/gnomad_cache.json"; out=json.load(open(cache)) if os.path.exists(cache) else {}
S=requests.Session()
def batch(ids):
    q="query{"+"".join(f"q{i}:variant(variantId:\"{v}\",dataset:gnomad_r4){{variant_id joint{{ac an}} exome{{ac an}} transcript_consequences{{hgvsp major_consequence gene_symbol}} flags}}" for i,v in enumerate(ids))+"}"
    for t in range(8):
        try:
            r=S.post("https://gnomad.broadinstitute.org/api/",json={"query":q},timeout=60)
            j=r.json()
            if "data" in j and j["data"]: return j
        except Exception as e: print("retry",t,type(e).__name__)
        time.sleep(min(30,3*2**t))
    raise RuntimeError("batch failed")
ids=[g for g in sel.gid.unique() if g not in out]
print("unique ids:",sel.gid.nunique(),"| remaining:",len(ids))
for i in range(0,len(ids),25):
    chunk=ids[i:i+25]; j=batch(chunk)
    for k,v in j["data"].items(): out[chunk[int(k[1:])]]=v
    if (i//25)%5==0: json.dump(out,open(cache,"w"))
    time.sleep(1.1)
json.dump(out,open(cache,"w"))
rows=[]
for _,r in sel.iterrows():
    v=out.get(r.gid); j=(v or {}).get("joint") or {}
    rows.append({**r.to_dict(),"ac":j.get("ac"),"an":j.get("an")})
g=pd.DataFrame(rows); g["af"]=g.ac/g.an
g.to_csv("/app/data/gnomad/clinvar_missense_af.csv",index=False)
for cls,sub in g.groupby("cls"):
    obs=sub.ac.fillna(0).gt(0).mean()
    print(f"{cls:18} n={len(sub):4} observed={obs:6.1%} median_AF={(sub.af.dropna().median() if sub.af.notna().any() else float('nan')):.2e} max_AF={sub.af.dropna().max():.2e}")
