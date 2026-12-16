"""Redocking validation: compare the top Vina pose with the crystallographic ligand pose.
RMSD uses an element-constrained Hungarian assignment on heavy atoms (symmetry-aware enough for these ligands)."""
import os, sys, json, glob
import numpy as np
from scipy.optimize import linear_sum_assignment
from Bio.PDB import PDBParser

DOCK="/app/analysis/dock"; OUT="/app/analysis/tables/"
p=PDBParser(QUIET=True)

def crystal_ligand(pdb, comp, chain=None):
    s=p.get_structure("x", pdb); coords=[]; elems=[]
    for ch in s[0]:
        if chain and ch.id!=chain: continue
        for r in ch:
            if r.resname.strip()==comp and r.id[0]!=" ":
                for a in r:
                    if a.element!="H":
                        coords.append(a.coord); elems.append(a.element.strip().upper())
    return np.array(coords), elems

def docked_poses(pdbqt):
    """All models in a Vina output file -> list of (coords, elems)."""
    models=[]; coords=[]; elems=[]
    with open(pdbqt) as f:
        for line in f:
            if line.startswith("MODEL"):
                if coords: models.append((np.array(coords), list(elems)))
                coords=[]; elems=[]
                continue
            if line.startswith("ENDMDL"):
                models.append((np.array(coords), list(elems))); coords=[]; elems=[]
                continue
            if line.startswith(("ATOM","HETATM")):
                atype=line[76:78].strip().upper()
                if not atype:
                    atype=line[12:16].strip()[0]
                if atype in ("H","HD","HS"): continue
                el={"A":"C","C":"C","N":"N","NA":"N","NS":"N","OA":"O","OS":"O","S":"S","SA":"S",
                    "F":"F","CL":"CL","BR":"BR","I":"I","P":"P"}.get(atype, atype)
                x,y,z=float(line[30:38]),float(line[38:46]),float(line[46:54])
                coords.append([x,y,z]); elems.append(el)
    if coords: models.append((np.array(coords), list(elems)))
    return models

def docked_pose(pdbqt):
    m=docked_poses(pdbqt)
    return m[0] if m else (np.zeros((0,3)), [])

def rmsd_hungarian(A, ea, B, eb):
    cost=np.full((len(A),len(B)), 1e6)
    for i,(a,el) in enumerate(zip(A,ea)):
        for j,(b,el2) in enumerate(zip(B,eb)):
            if el==el2: cost[i,j]=np.sum((a-b)**2)
    r,c=linear_sum_assignment(cost)
    d=[cost[i,j] for i,j in zip(r,c) if cost[i,j]<1e5]
    return float(np.sqrt(np.mean(d))), len(d)

cases=[("GLS_allosteric_site","telaglenastat","/app/data/raw/pdb/5HL1.pdb","63J","A"),
       ("ALK_control","crizotinib","/app/data/raw/pdb/2XP2.pdb","VGH",None),
       ("GLS_active_site","L-glutamate","/app/data/raw/pdb/3CZD.pdb","GLU",None)]
rows=[]
for rec,lig,pdb,comp,chain in cases:
    f=os.path.join(DOCK,"runs",f"{rec}__{lig}.pdbqt")
    if not os.path.exists(f):
        print("missing pose:", f); continue
    B,eb=crystal_ligand(pdb,comp,chain)
    models=docked_poses(f)
    res=[]
    for A,ea in models:
        r,n=rmsd_hungarian(A,ea,B,eb)
        res.append((r,float(np.linalg.norm(A.mean(axis=0)-B.mean(axis=0))),n))
    r0,cd0,n0=res[0]
    rbest=min(x[0] for x in res)
    rows.append(dict(receptor=rec, ligand=lig, crystal_ligand=comp, pdb=os.path.basename(pdb),
                     n_docked_heavy=len(models[0][0]), n_crystal_heavy=len(B), matched=n0,
                     rmsd_top_pose_A=round(r0,2), best_rmsd_among_poses_A=round(rbest,2),
                     centroid_dist_top_pose_A=round(cd0,2), n_poses=len(models)))
    print(rows[-1])
json.dump(rows, open(OUT+"redocking_validation.json","w"), indent=1)
