import json, glob, os, sys
import pandas as pd, numpy as np
sys.path.insert(0,"scripts")
from dock_lib import parse_pdbqt_poses_ordered, build_order_map, rmsd_to_crystal, parse_affinity_table, receptor_contacts
from struct_prep import parse_cif_mol
man=json.load(open("data/docking/manifest.json"))
df=pd.read_csv("results/dock/all_runs.tsv",sep="\t")
# per receptor/ligand summary
summ=df.groupby(["receptor","ligand_tag","ligand"]).agg(
    affinity_mean=("best_affinity","mean"),affinity_sd=("best_affinity","std"),
    affinity_min=("best_affinity","min"),
    rmsd_mean=("top_pose_RMSD_A","mean"),rmsd_sd=("top_pose_RMSD_A","std"),
    n=("seed","nunique")).reset_index()
summ=summ.round(2)
summ.to_csv("results/dock_summary.tsv",sep="\t",index=False)
print(summ.to_string(index=False))

# baricitinib contact analysis on each receptor using best-seed top pose
print("\n=== baricitinib (3JW) pocket contacts ===")
contact_rows=[]
for rec in ["4WSQ","5L4Q","5TE0","8GMC","8GMD","9QB5","4W9X","6VN8"]:
    logs=sorted(glob.glob(f"results/dock/{rec}__4W9X_3JW__s*.log"))
    best=sorted(logs, key=lambda l: parse_affinity_table(l)[0][1])[0]
    out=best.replace(".log",".pdbqt")
    pose=parse_pdbqt_poses_ordered(out)[0]
    res,hb=receptor_contacts(pose, f"data/docking/rec/{rec}.pdbqt", cutoff=4.0, hb_cut=3.5)
    contact_rows.append({"receptor":rec,"n_contacts_4A":len(res),
        "contact_res":",".join(f"{a}{n}" for (n,a) in sorted(res)),
        "hbond_res":",".join(f"{a}{n}" for (n,a),_,_ in hb),"n_hbonds":len(hb),
        "best_affinity":parse_affinity_table(best)[0][1]})
cdf=pd.DataFrame(contact_rows); cdf.to_csv("results/baricitinib_contacts.tsv",sep="\t",index=False)
print(cdf[["receptor","best_affinity","n_contacts_4A","n_hbonds","hbond_res"]].to_string(index=False))

# redocking summary
red=df[df.ligand_tag=="native"].groupby("receptor").agg(
    aff_mean=("best_affinity","mean"),rmsd_mean=("top_pose_RMSD_A","mean"),
    rmsd_min=("top_pose_RMSD_A","min")).round(2)
red.to_csv("results/redocking_controls.tsv",sep="\t")
print("\n=== redocking controls ===\n",red)

# baricitinib vs native vs dex mean score per receptor
piv=df.groupby(["receptor","ligand_tag"]).best_affinity.mean().unstack().round(2)
piv.to_csv("results/score_matrix.tsv",sep="\t")
print("\n=== mean affinity (kcal/mol) ===\n",piv)
