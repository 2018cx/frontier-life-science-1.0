import pandas as pd, numpy as np, json, glob, re
from scipy import stats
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
df["cls"]=df.classification.map(simp)
df["res"]=df.protein_change.map(lambda pc: (lambda m: int(m.group(1)) if m else np.nan)(re.search(r"[A-Za-z*]?(\d+)",str(pc))))
def tg(t):
    t=str(t).lower()
    if "hypertrophic" in t: return "HCM"
    if "dilated" in t: return "DCM"
    if "noncompaction" in t: return "LVNC"
    if "storage" in t: return "Myosin storage"
    if "restrictive" in t: return "RCM"
    return "other/unspecified"
df["trait"]=df.traits.map(tg)
plp=df[df.cls.isin(["Pathogenic","Likely pathogenic"])]
blb=df[df.cls.isin(["Benign","Likely benign"])]
# 1. missense vs truncating among HCM P/LP and DCM P/LP
for trait in ["HCM","DCM"]:
    sub=plp[plp.trait==trait]
    mis=sub.consequence.fillna("").str.contains("missense").sum()
    tru=sub.consequence.fillna("").str.contains("frameshift|nonsense|splice").sum()
    other=len(sub)-mis-tru
    print(f"{trait} P/LP: n={len(sub)} missense={mis} ({mis/len(sub):.1%}) truncating/splice={tru} other={other}")
# Fisher: HCM P/LP vs DCM P/LP missense proportion
hcm=plp[plp.trait=="HCM"]; dcm=plp[plp.trait=="DCM"]
tab=[[hcm.consequence.fillna('').str.contains('missense').sum(), (~hcm.consequence.fillna('').str.contains('missense')).sum()],
     [dcm.consequence.fillna('').str.contains('missense').sum(), (~dcm.consequence.fillna('').str.contains('missense')).sum()]]
print("Fisher HCM-vs-DCM missense enrichment:",stats.fisher_exact(tab))
# 2. gnomAD AF separation
g=pd.read_csv("/app/data/gnomad/clinvar_missense_af.csv")
g["af"]=pd.to_numeric(g.af,errors="coerce").fillna(0)
g["observed"]=g.ac.fillna(0)>0
P=g[g.cls.isin(["Pathogenic","Likely pathogenic"])]; B=g[g.cls.isin(["Benign","Likely benign"])]
print("\nP/LP n=%d B/LB n=%d"%(len(P),len(B)))
print("observed in gnomAD: P/LP %.1f%% vs B/LB %.1f%%"%(100*P.observed.mean(),100*B.observed.mean()))
print("Fisher observed:",stats.fisher_exact([[P.observed.sum(),len(P)-P.observed.sum()],[B.observed.sum(),len(B)-B.observed.sum()]]))
print("Mann-Whitney AF (all incl zeros): U p =",stats.mannwhitneyu(P.af,B.af,alternative="two-sided"))
print("max AF P/LP=%.2e  max AF B/LB=%.2e"%(P.af.max(),B.af.max()))
# among observed only
Po=P[P.observed]; Bo=B[B.observed]
print("among observed: median AF P/LP=%.2e (n=%d) vs B/LB=%.2e (n=%d)"%(Po.af.median(),len(Po),Bo.af.median(),len(Bo)))
# 3. expert panel / multiple submitter support for HCM P/LP
rev=hcm.review.value_counts()
print("\nHCM P/LP review status:\n",rev.to_string())
strong=hcm.review.str.contains("expert panel|multiple submitters").sum()
print("HCM P/LP with expert panel or conflict-free multi-submitter:",strong,"/",len(hcm))
# 4. unique HCM P/LP alleles and hotspots with protein names
hcm_mis=hcm[hcm.consequence.fillna('').str.contains('missense')]
print("\nunique HCM P/LP missense records:",len(hcm_mis),"| unique protein changes:",hcm_mis.protein_change.nunique())
top=hcm_mis.protein_change.value_counts().head(12)
print(top.to_string())
# 5. domain distribution for HCM P/LP missense vs B/LB missense
def dom(r):
    if pd.isna(r): return "unknown"
    if r<85: return "N-term/SH3"
    if r<=778: return "motor(85-778)"
    if r<=935: return "converter/lever(779-935)"
    return "tail(936-1935)"
hcm_mis=hcm_mis.assign(domain=hcm_mis.res.map(dom))
b_mis=blb[blb.consequence.fillna('').str.contains('missense')].assign(domain=blb[blb.consequence.fillna('').str.contains('missense')].res.map(dom))
print("\nHCM P/LP missense domains:\n",hcm_mis.domain.value_counts().to_string())
print("\nB/LB missense domains:\n",b_mis.domain.value_counts().to_string())
