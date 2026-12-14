import json, os, subprocess, sys, time, statistics
sys.path.insert(0,"scripts")
from dock_lib import (parse_pdbqt_poses_ordered, build_order_map,
                      rmsd_to_crystal, parse_affinity_table, receptor_contacts)
from struct_prep import parse_cif_mol

VINA="bin/vina.sh"; REC="data/docking/rec"; LIG="data/docking/lig"; OUT="results/dock"
os.makedirs(OUT, exist_ok=True)
man=json.load(open("data/docking/manifest.json"))
SEEDS=[11,22,33]; EXH=10; BOX=22
receptors=["4WSQ","5L4Q","5TE0","8GMC","8GMD","9QB5","4W9X","6VN8"]

# ligand -> (pdbqt, ccd for names or None, tag)
ligands_native={p: (f"{LIG}/{p}_{man[p]['ligand']}_H.pdbqt", man[p]['ligand'], "native") for p in receptors}
jobs=[]
for p in receptors:
    jobs.append((p,)+ligands_native[p])
    jobs.append((p, f"{LIG}/4W9X_3JW_H.pdbqt","3JW","baricitinib"))
    jobs.append((p, f"{LIG}/pubchem_dexamethasone_H.pdbqt", None, "dexamethasone"))
# independent PubChem baricitinib conformer on two receptors
for p in ["4WSQ","4W9X"]:
    jobs.append((p, f"{LIG}/pubchem_baricitinib_H.pdbqt", None, "baricitinib_pubchem"))

print(f"{len(jobs)} job specs x {len(SEEDS)} seeds = {len(jobs)*len(SEEDS)} runs")
records=[]
t0=time.time()
for n,(rec, ligpdbqt, ccd, tag) in enumerate(jobs):
    cx,cy,cz=man[rec]["box_center"]
    # RMSD only when docking the receptor's own co-crystallized ligand
    ordered_names=None
    if ccd is not None and ccd == man[rec]["ligand"]:
        tmol,tnames=parse_cif_mol(f"data/ccd/{ccd}.cif")
        omp,_=build_order_map(ligpdbqt, tmol, tnames)
        ordered_names=[tnames[j] for j in omp]
    for seed in SEEDS:
        tagname=os.path.basename(ligpdbqt).replace("_H.pdbqt","")
        base=f"{rec}__{tagname}__s{seed}"
        outp=f"{OUT}/{base}.pdbqt"; logp=f"{OUT}/{base}.log"
        if not os.path.exists(outp):
            cmd=[VINA,"--receptor",f"{REC}/{rec}.pdbqt","--ligand",ligpdbqt,
                 "--center_x",str(cx),"--center_y",str(cy),"--center_z",str(cz),
                 "--size_x",str(BOX),"--size_y",str(BOX),"--size_z",str(BOX),
                 "--exhaustiveness",str(EXH),"--seed",str(seed),"--num_modes","10",
                 "--out",outp]
            r=subprocess.run(cmd, stdout=open(logp,"w"), stderr=subprocess.STDOUT)
            if r.returncode!=0:
                print("FAILED",base); continue
        aff=parse_affinity_table(logp)
        recd={"receptor":rec,"ligand_tag":tag,"ligand":tagname,"seed":seed,
              "best_affinity":aff[0][1],"n_modes":len(aff)}
        if ordered_names is not None:
            poses=parse_pdbqt_poses_ordered(outp)
            rmsd,nat=rmsd_to_crystal(poses[0], ordered_names, man[rec]["crystal_xyz"])
            recd["top_pose_RMSD_A"]=round(rmsd,3)
        records.append(recd)
    print(f"[{n+1}/{len(jobs)}] {rec:5} {tag:20} elapsed {time.time()-t0:.0f}s", flush=True)
json.dump(records, open(f"{OUT}/all_runs.json","w"), indent=1)
import pandas as pd
df=pd.DataFrame(records)
df.to_csv(f"{OUT}/all_runs.tsv", sep="\t", index=False)
print(df.groupby(["receptor","ligand_tag"])["best_affinity"].agg(["mean","min","count"]).round(2))
