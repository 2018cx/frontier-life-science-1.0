import sys, json, glob, re
import numpy as np, pandas as pd
sys.path.insert(0,"scripts")
from dock_lib import parse_pdbqt_poses_ordered, parse_affinity_table, receptor_contacts
man=json.load(open("data/docking/manifest.json"))
bcon=pd.read_csv("results/baricitinib_contacts.tsv",sep="\t").set_index("receptor")
dcon=pd.read_csv("results/dexamethasone_contacts.tsv",sep="\t").set_index("receptor")
def resset(s): return {(int(m.group(2)),m.group(1)) for m in re.finditer(r"([A-Z]{3})(\d+)",s)}
rows=[]
for rec in ["4WSQ","5L4Q","5TE0","8GMC","8GMD","9QB5"]:
    logs=sorted(glob.glob(f"results/dock/{rec}__4W9X_3JW__s*.log"))
    best=min(logs,key=lambda l:parse_affinity_table(l)[0][1])
    pose=parse_pdbqt_poses_ordered(best.replace(".log",".pdbqt"))[0]
    bcent=np.mean([p[1] for p in pose],axis=0)
    ncent=np.mean(list(man[rec]["crystal_xyz"].values()),axis=0)
    native=[("X",v) for v in man[rec]["crystal_xyz"].values()]
    nres,_=receptor_contacts(native,f"data/docking/rec/{rec}.pdbqt",4.0,3.5)
    bset=resset(bcon.loc[rec,"contact_res"])
    rows.append([rec, round(float(np.linalg.norm(bcent-ncent)),2),
                 len(bset&set(nres)), len(set(nres)),
                 "CYS129" in bcon.loc[rec,"hbond_res"], "CYS129" in str(dcon.loc[rec,"Hbonds"])])
df=pd.DataFrame(rows,columns=["receptor","bar_vs_native_centroid_A","shared_contacts",
                              "native_n_contacts","bar_hingeCys129_Hbond","dex_hingeCys129_Hbond"])
df.to_csv("results/pose_overlap.tsv",sep="\t",index=False)
print(df.to_string(index=False))
print("\nbar Asp194 H-bond in",sum("ASP194" in str(x) for x in bcon.loc[["4WSQ","5L4Q","5TE0","8GMC","8GMD","9QB5"],"hbond_res"]),"/6")
print("dex Cys129 hinge H-bond in",sum("CYS129" in str(x) for x in dcon.loc[["4WSQ","5L4Q","5TE0","8GMC","8GMD","9QB5"],"Hbonds"]),"/6")
