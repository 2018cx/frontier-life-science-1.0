import sys, pickle, numpy as np, pandas as pd
sys.path.insert(0,'/app/analysis')
from struct_util import kabsch, apply
rows=pickle.load(open("/app/analysis/struct_rows.pkl","rb"))
bykey={(o["pdb"],o["chain"]):o for o in rows}
# active reference: dasatinib-bound ABL1 2GQG chain A
ref=bykey[("2GQG","A")]
core_ref=ref["coord_core"]
out=[]
for o in rows:
    if o["group"]=="other_imatinib" and o.get("lig_centroid_hinge",99)>15: continue
    common=[p for p in core_ref if p in o["coord_core"]]
    if len(common)<20: continue
    P=np.array([o["coord_core"][p] for p in common]); Q=np.array([core_ref[p] for p in common])
    R,pc,qc=kabsch(P,Q)
    def rmsd(dct,keys):
        ks=[k for k in keys if k in dct and k in (ref["coord_aC"] if keys is aC else ref["coord_aloop"])]
        if len(ks)<5: return np.nan
        A=apply(R,pc,qc,np.array([o[  "coord_aC" if keys is aC else "coord_aloop"][k] for k in ks]))
        B=np.array([ref["coord_aC" if keys is aC else "coord_aloop"][k] for k in ks])
        return float(np.sqrt(((A-B)**2).sum(1).mean()))
    aC=list(range(281,297)); ALOOP=list(range(381,403))
    d={"pdb":o["pdb"],"chain":o["chain"],"group":o["group"],
       "core_rmsd":float(np.sqrt(((apply(R,pc,qc,P)-Q)**2).sum(1).mean())),
       "aC_rmsd":rmsd(o,aC),"aloop_rmsd":rmsd(o,ALOOP)}
    if o.get("E286_CA") is not None:
        d["E286_disp"]=float(np.linalg.norm(apply(R,pc,qc,o["E286_CA"][None,:])[0]-ref["E286_CA"]))
    if o.get("F382_ring") is not None:
        d["F382_disp"]=float(np.linalg.norm(apply(R,pc,qc,o["F382_ring"][None,:])[0]-ref["F382_ring"]))
    if "lig_coords" in o:
        d["lig_rmsd_vs_1IEP"]=np.nan
    out.append(d)
df=pd.DataFrame(out)
# ligand pose RMSD vs 1IEP chain A
ref_lig=bykey[("1IEP","A")].get("lig_coords")
if ref_lig:
    for o in rows:
        if "lig_coords" not in o: continue
        common=[p for p in core_ref if p in o["coord_core"]]
        P=np.array([o["coord_core"][p] for p in common]); Q=np.array([core_ref[p] for p in common])
        R,pc,qc=kabsch(P,Q)
        names=[n for n in ref_lig if n in o["lig_coords"]]
        A=apply(R,pc,qc,np.array([o["lig_coords"][n] for n in names]))
        B=apply(R,pc,qc,np.array([ref_lig[n] for n in names]))   # reference ligand in same frame
        v=float(np.sqrt(((A-B)**2).sum(1).mean()))
        m=(df.pdb==o["pdb"])&(df.chain==o["chain"])
        df.loc[m,"lig_rmsd_vs_1IEP"]=v
df.to_csv("/app/analysis/superpose_metrics.csv",index=False)
pd.set_option("display.width",250)
print(df.groupby("group")[["core_rmsd","aC_rmsd","aloop_rmsd","E286_disp","F382_disp","lig_rmsd_vs_1IEP"]].agg(["count","median","min","max"]).round(2).to_string())
print("\n=== ABL1 imatinib chains (excluding 7N9G) ===")
s=df[(df.group=="ABL1_imatinib")&(df.pdb!="7N9G")]
print(s.round(2).to_string(index=False))
print("\n=== selected controls ===")
c=df[df.group=="ABL1_control"].sort_values("aC_rmsd")
print(c.round(2).to_string(index=False))
