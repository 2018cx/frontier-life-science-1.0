import sys, json, glob
import numpy as np, pandas as pd
sys.path.insert(0,"scripts")
from dock_lib import parse_pdbqt_poses_ordered, build_order_map, rmsd_to_crystal
from struct_prep import parse_cif_mol
man=json.load(open("data/docking/manifest.json"))
rows=[]
for rec,lig in [("4WSQ","KSA"),("5L4Q","LKB"),("5TE0","XIN"),("8GMC","YFV"),
                ("8GMD","ZRR"),("9QB5","F7I"),("4W9X","3JW"),("6VN8","3JW")]:
    tmol,tnames=parse_cif_mol(f"data/ccd/{lig}.cif")
    inp=f"data/docking/lig/{rec}_{lig}_H.pdbqt"
    mp,_=build_order_map(inp,tmol,tnames); names=[tnames[j] for j in mp]
    for log in sorted(glob.glob(f"results/dock/{rec}__{rec}_{lig}__s*.log")):
        poses=parse_pdbqt_poses_ordered(log.replace(".log",".pdbqt"))
        rmsds=[rmsd_to_crystal(p,names,man[rec]["crystal_xyz"])[0] for p in poses]
        rows.append([rec,lig,log.split("__")[-1].replace(".log",""),
                     round(min(rmsds),2),round(rmsds[0],2),int(np.argmin(rmsds))+1])
df=pd.DataFrame(rows,columns=["receptor","ligand","seed","best_mode_RMSD","top1_RMSD","best_mode_rank"])
df.to_csv("results/redock_ensemble_rmsd.tsv",sep="\t",index=False)
print(df.groupby(["receptor","ligand"]).agg(best_mode_min=("best_mode_RMSD","min"),
      top1_mean=("top1_RMSD","mean"),worst_rank_of_best=("best_mode_rank","max")).to_string())
