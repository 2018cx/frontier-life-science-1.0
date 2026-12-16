import sys, os, json, time
sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np
from concurrent.futures import ProcessPoolExecutor
from dock_pipeline import prep_ligand, run_one, RECEPTORS, LIGDIR, OUTDIR, DOCK
import requests

OUT="/app/analysis/tables/"
ligs=json.load(open(OUT+"pubchem_ligand_set.json"))
# add the two PDB co-crystallised GLS inhibitors (chem comp SMILES)
pdb_ligs={"UPGL_5XX":"O=C(Cc1ccccc1)Nc2sc(N[C@@H]3CCN(C3)c4sc(NC(=O)Cc5ccccc5)nn4)nn2",
          "UPGL_Q9A":"CC(=O)Nc1sc(N[C@H]2CCN(C2)c3sc(NC(C)=O)nn3)nn1"}
smiles={}
for name,rec in ligs.items():
    if name in ("crizotinib",): continue
    smiles[name]=rec["SMILES"]
smiles["crizotinib"]=ligs["crizotinib"]["SMILES"]
smiles.update(pdb_ligs)
# drop duplicates by SMILES
seen={}; clean={}
for k,v in smiles.items():
    if v in seen: continue
    seen[v]=k; clean[k]=v
print("ligands:", len(clean))
paths={}
for name,smi in clean.items():
    try:
        p=prep_ligand(name, smi)
        if p: paths[name]=p
    except Exception as e:
        print("prep failed", name, repr(e)[:120])
print("prepared:", len(paths))
json.dump({k:v for k,v in paths.items()}, open(DOCK+"/ligand_paths.json","w"), indent=1)

jobs=[]
for rec in ["GLS_active_site","GLS_allosteric_site"]:
    for name,p in paths.items():
        jobs.append((rec,name,p,8,42))
# ALK control: only crizotinib + a subset of controls
for name in ["crizotinib","telaglenastat","BPTES","compound 968","erlotinib","imatinib","dasatinib","gefitinib","sorafenib","pazopanib","sunitinib","memantine","donepezil","aspirin","metformin"]:
    if name in paths:
        jobs.append(("ALK_control",name,paths[name],8,42))
print("jobs:", len(jobs))
t0=time.time()
with ProcessPoolExecutor(max_workers=6) as ex:
    results=list(ex.map(run_one, jobs))
print(f"done in {time.time()-t0:.0f}s")
rows=[]
for rec,name,r in results:
    rows.append(dict(receptor=rec, ligand=name, **r))
df=pd.DataFrame(rows)
df.to_csv(OUT+"docking_scores_raw.csv", index=False)
print(df.head())
print(df.groupby("receptor")["best"].describe())
