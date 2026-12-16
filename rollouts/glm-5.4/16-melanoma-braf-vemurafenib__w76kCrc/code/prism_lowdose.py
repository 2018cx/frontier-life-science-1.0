"""Low-dose vemurafenib effect (possible paradoxical pathway activation) in BRAF-WT vs V600E lines.
Uses raw replicate-collapsed LFC at the three lowest doses of each vemurafenib plate."""
import numpy as np, pandas as pd, re
from scipy.stats import mannwhitneyu
P="/app/data/raw/prism"
lfc=pd.read_csv(f"{P}/prism-repurposing-20q2-secondary-screen-replicate-collapsed-logfold-change.csv",index_col=0)
t=pd.read_csv(f"{P}/prism-repurposing-20q2-secondary-screen-replicate-collapsed-treatment-info.csv")
meta=pd.read_csv("/app/analysis/tables/depmap_model_braf_class.csv",index_col=0)
v=t[t.name=="vemurafenib"].copy()
rows=[]
for b,g in v.groupby("broad_id"):
    low=g[g.dose<=0.04].column_name.tolist(); high=g[g.dose>=2.5].column_name.tolist()
    for idx in lfc.index:
        if "FAILED" in idx: continue
        mid=re.sub(r"^(PR500|PR300)_","",idx).split("_")[0]
        if mid not in meta.index: continue
        r=meta.loc[mid]
        rows.append(dict(plate=b,line=mid,cls=r.BRAF_class,lineage=r.OncotreeLineage,skin=r.OncotreeLineage=="Skin",
                         low=lfc.loc[idx,low].mean(),high=lfc.loc[idx,high].mean()))
d=pd.DataFrame(rows)
out=[]
for (plate,grp),s in d.groupby(["plate","skin"]):
    for scope,ss in [("all lines",s),("skin lines",s[s.skin])]:
        if len(ss)==0: continue
        a=ss[ss.cls=="V600E"].low.dropna(); b=ss[ss.cls=="BRAF_WT"].low.dropna()
        out.append(dict(plate=plate,scope=scope,n_V600E=len(a),n_WT=len(b),median_lowdose_LFC_V600E=a.median(),median_lowdose_LFC_WT=b.median(),
                        frac_WT_LFC_gt_0p2=(b>0.2).mean(),frac_V600E_LFC_gt_0p2=(a>0.2).mean(),
                        p_mwu=mannwhitneyu(a,b).pvalue if len(a)>2 and len(b)>2 else np.nan))
o=pd.DataFrame(out); print(o.round(4).to_string()); o.to_csv("/app/analysis/tables/prism_vemurafenib_lowdose_paradox.csv",index=False)
