"""Signature reversal: crizotinib vs AD signatures, with all other drugs in GSE164788 as the null distribution."""
import sys, json
import pandas as pd, numpy as np
from scipy import stats

OUT="/app/analysis/tables/"
log=pd.read_pickle(OUT+"GSE164788_log2cpm.pkl")
meta=pd.read_csv(OUT+"GSE164788_sample_metadata_full.csv", index_col=0)
mat=pd.read_pickle(OUT+"GSE164788_counts_symbol.pkl")

def signature(drug, conc, min_expr=1.0, min_lib=50000):
    sel=meta[(meta.drug_treatment==drug) & (meta.drug_concentration_um==conc)]
    sel=sel[sel.libsize>=min_lib]
    if len(sel)<2: return None
    b=sel.batch.iloc[0]
    ctrl=meta[(meta.drug_treatment=="dmso") & (meta.batch==b) & (meta.libsize>=min_lib)]
    if len(ctrl)<3: return None
    keep=(log[ctrl.index].mean(axis=1)>=min_expr) | (log[sel.index].mean(axis=1)>=min_expr)
    a=log.loc[keep, sel.index].values; c=log.loc[keep, ctrl.index].values
    lfc=a.mean(axis=1)-c.mean(axis=1)
    n1,n2=a.shape[1],c.shape[1]
    s2=((a.var(axis=1,ddof=1)*(n1-1))+(c.var(axis=1,ddof=1)*(n2-1)))/(n1+n2-2)
    t=lfc/(np.sqrt(s2*(1/n1+1/n2))+1e-9)
    return pd.DataFrame({"lfc":lfc,"t":t}, index=log.index[keep])

# ---------- AD signatures ----------
def ad_signature():
    # (a) GSE131617 Braak V-VI vs Braak 0 (subject-level mean of 3 cortical regions)
    subj=pd.read_csv(OUT+"GSE131617_subject_level.csv", index_col=0)
    G=pd.read_csv(OUT+"GSE131617_gene_level.csv", index_col=0)   # only module genes -> insufficient
    return subj

# build full-gene AD signatures from the expression matrices
X13=pd.read_pickle(OUT+"GSE131617_expr.pkl")
m13=pd.read_csv(OUT+"GSE131617_sample_metadata.csv", index_col=0)
mp13=pd.read_pickle(OUT+"GPL5175_probe2gene.pkl")
X13.index=X13.index.astype(str); mp13["probe"]=mp13["probe"].astype(str)
mp13=mp13[mp13.probe.isin(X13.index)]
X13s=X13.loc[mp13.probe.unique()]
means=X13s.mean(axis=1)
mp13b=mp13.assign(mean=mp13.probe.map(means)).sort_values("mean",ascending=False).drop_duplicates("symbol")
sym2probe=dict(zip(mp13b.symbol, mp13b.probe))
braak=m13["braak nft stage"].map({"0":0,"I-II":1,"III-IV":2,"V-VI":3})
hi=m13.index[braak==3]; lo=m13.index[braak==0]
a=X13s[hi].values; c=X13s[lo].values
lfc13=pd.Series(a.mean(axis=1)-c.mean(axis=1), index=X13s.index)
n1,n2=a.shape[1],c.shape[1]
s2=((a.var(axis=1,ddof=1)*(n1-1))+(c.var(axis=1,ddof=1)*(n2-1)))/(n1+n2-2)
t13=pd.Series(lfc13.values/(np.sqrt(s2*(1/n1+1/n2))+1e-9), index=X13s.index)
ad13=pd.DataFrame({"lfc":lfc13,"t":t13})
ad13["symbol"]=[mp13[mp13.probe==p].symbol.iloc[0] for p in ad13.index]
ad13=ad13.dropna(subset=["symbol"]).drop_duplicates("symbol").set_index("symbol")
ad13.to_csv(OUT+"AD_signature_GSE131617_BraakVVI_vs_0.csv")
print("AD signature (Braak V-VI vs 0, GSE131617):", ad13.shape)

X48=pd.read_pickle(OUT+"GSE48350_expr.pkl"); X48=np.log2(X48.clip(lower=0.01))
m48=pd.read_csv(OUT+"GSE48350_sample_metadata.csv", index_col=0)
mp48=pd.read_pickle(OUT+"GPL570_probe2gene.pkl")
X48.index=X48.index.astype(str); mp48["probe"]=mp48["probe"].astype(str)
mp48=mp48[mp48.probe.isin(X48.index)]
X48s=X48.loc[mp48.probe.unique()]
means48=X48s.mean(axis=1)
mp48b=mp48.assign(mean=mp48.probe.map(means48)).sort_values("mean",ascending=False).drop_duplicates("symbol")
suf=m48["individual"].astype(str).str.split(",").str[-1].str.strip()
hi=m48.index[suf=="AA"]; lo=m48.index[suf=="C"]
a=X48s[hi].values; c=X48s[lo].values
lfc48=pd.Series(a.mean(axis=1)-c.mean(axis=1), index=X48s.index)
n1,n2=a.shape[1],c.shape[1]
s2=((a.var(axis=1,ddof=1)*(n1-1))+(c.var(axis=1,ddof=1)*(n2-1)))/(n1+n2-2)
t48=pd.Series(lfc48.values/(np.sqrt(s2*(1/n1+1/n2))+1e-9), index=X48s.index)
ad48=pd.DataFrame({"lfc":lfc48,"t":t48})
ad48["symbol"]=[mp48[mp48.probe==p].symbol.iloc[0] for p in ad48.index]
ad48=ad48.dropna(subset=["symbol"]).drop_duplicates("symbol").set_index("symbol")
ad48.to_csv(OUT+"AD_signature_GSE48350_AD_vs_control.csv")
print("AD signature (AD vs control, GSE48350):", ad48.shape)

# ---------- drug signatures ----------
drugs=sorted(meta.drug_treatment.dropna().unique())
rows=[]
sigs={}
for d in drugs:
    if d=="dmso": continue
    concs=sorted(meta[meta.drug_treatment==d].drug_concentration_um.dropna().unique())
    for c in concs:
        s=signature(d, c)
        if s is None: continue
        sigs[(d,c)]=s
print("drug signatures computed:", len(sigs))

def enrichment(sig, ad, n=200):
    """Signed enrichment: mean rank of AD-up genes minus AD-down genes in the drug signature (scaled)."""
    common=sig.index.intersection(ad.index)
    if len(common)<2000: return np.nan, np.nan, 0
    s=sig.loc[common,"lfc"]; a=ad.loc[common,"lfc"]
    r_s=stats.rankdata(s.values)/len(s)
    up=a.nlargest(n).index; dn=a.nsmallest(n).index
    up_r=np.mean([r_s[list(s.index).index(g)] if g in s.index else np.nan for g in up])
    dn_r=np.mean([r_s[list(s.index).index(g)] if g in s.index else np.nan for g in dn])
    return float(dn_r-up_r), stats.spearmanr(s.values, a.values)[0], len(common)

res_rows=[]
for (d,c),s in sigs.items():
    row=dict(drug=d, conc=c, n_drug=int(((meta.drug_treatment==d)&(meta.drug_concentration_um==c)).sum()))
    for name,ad in [("braak",ad13),("ADctrl",ad48)]:
        esc, rho, ncommon=enrichment(s,ad)
        row[f"enrich_{name}"]=esc; row[f"spearman_{name}"]=rho; row[f"ncommon_{name}"]=ncommon
    res_rows.append(row)
res=pd.DataFrame(res_rows)
res.to_csv(OUT+"GSE164788_drug_reversal_scores.csv", index=False)
cri=res[res.drug=="crizotinib"]
print("\ncrizotinib reversal scores:"); print(cri.to_string(index=False))
for name in ["braak","ADctrl"]:
    sub=res.dropna(subset=[f"spearman_{name}"])
    cri_vals=cri[f"spearman_{name}"].values
    print(f"\n{name}: crizotinib Spearman = {cri_vals}")
    print(f"  all drugs Spearman: median={sub[f'spearman_{name}'].median():.3f}, IQR=({sub[f'spearman_{name}'].quantile(0.25):.3f},{sub[f'spearman_{name}'].quantile(0.75):.3f})")
    for v in cri_vals:
        pct=(sub[f"spearman_{name}"]<v).mean()*100
        print(f"  crizotinib value {v:.3f} is at percentile {pct:.1f} (lower = more reversing)")
    print("  most reversing drugs:", sub.nsmallest(8,f"spearman_{name}")[["drug","conc",f"spearman_{name}"]].to_dict("records"))

# ---------- similarity of crizotinib signature to other drugs ----------
cri_sig=sigs.get(("crizotinib",1.0))
sim=[]
for (d,c),s in sigs.items():
    common=cri_sig.index.intersection(s.index)
    if len(common)<1000: continue
    rho,_=stats.spearmanr(cri_sig.loc[common,"lfc"], s.loc[common,"lfc"])
    sim.append(dict(drug=d, conc=c, rho_with_crizotinib_1uM=float(rho), n=len(common)))
sim=pd.DataFrame(sim).sort_values("rho_with_crizotinib_1uM", ascending=False)
sim.to_csv(OUT+"GSE164788_similarity_to_crizotinib.csv", index=False)
print("\nDrugs most similar to crizotinib 1 uM:"); print(sim.head(15).to_string(index=False))
print("\nALK/MET/ROS1 inhibitors in screen:")
print(sim[sim.drug.isin(["ceritinib","pf-06463922","pf04217903","cabozantinib","nvp-tae684","crizotinib"])].to_string(index=False))

# ---------- 10 uM crizotinib with relaxed filter ----------
s10=signature("crizotinib", 10.0, min_lib=1000)
if s10 is not None:
    s10.to_csv(OUT+"GSE164788_crizotinib_10uM_signature_relaxed.csv")
    common=s10.index.intersection(ad13.index)
    rho,_=stats.spearmanr(s10.loc[common,"lfc"], ad13.loc[common,"lfc"])
    print(f"\n10 uM crizotinib (relaxed filter, n=3 low-depth): Spearman with Braak signature = {rho:.3f} over {len(common)} genes")
    print("   GLS lfc:", float(s10.loc["GLS","lfc"]) if "GLS" in s10.index else None)
json.dump({"n_signatures":len(sigs)}, open(OUT+"GSE164788_reversal_summary.json","w"), indent=1)
print("\nDONE reversal")
