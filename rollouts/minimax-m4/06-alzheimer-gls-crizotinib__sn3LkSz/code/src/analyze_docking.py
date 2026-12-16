"""Summarise docking: crizotinib vs known GLS inhibitors vs decoy drugs, per receptor."""
import json, glob, numpy as np, pandas as pd
from scipy import stats
OUT="/app/analysis/tables/"
rows=[]
for f in glob.glob("/app/analysis/dock/runs/*.json"):
    d=json.load(open(f))
    if d.get("best") is None: continue
    rows.append(dict(receptor=d["receptor"], ligand=d["ligand"], best=d["best"], mean_top3=d.get("mean_top3"),
                     seconds=d.get("seconds"), seed=d.get("seed"), exhaustiveness=d.get("exhaustiveness")))
df=pd.DataFrame(rows)
KNOWN=["telaglenastat","BPTES","compound 968","UPGL_5XX","UPGL_Q9A"]
df["class"]=np.where(df.ligand=="crizotinib","test (crizotinib)",
            np.where(df.ligand.isin(KNOWN),"known GLS inhibitor",
            np.where(df.ligand=="L-glutamate","substrate/product","decoy drug")))
df.to_csv(OUT+"docking_scores_raw.csv", index=False)
for rec, d in df.groupby("receptor"):
    print("=====", rec, f"(n={len(d)})")
    dd=d.sort_values("best")
    print(dd[["ligand","class","best","mean_top3"]].to_string(index=False))
    dec=d[d["class"]=="decoy drug"]["best"]
    cri=d[d.ligand=="crizotinib"]["best"]
    if len(dec)>2 and len(cri):
        z=(cri.iloc[0]-dec.mean())/dec.std()
        print(f"   decoy panel: n={len(dec)} mean={dec.mean():.2f} sd={dec.std():.2f} min={dec.min():.2f} max={dec.max():.2f}")
        print(f"   crizotinib={cri.iloc[0]:.2f} -> z={z:+.2f} vs decoys; rank {int((d['best']<=cri.iloc[0]).sum())}/{len(d)}")
        print(f"   known GLS inhibitors: {d[d['class']=='known GLS inhibitor'][['ligand','best']].to_dict('records')}")
