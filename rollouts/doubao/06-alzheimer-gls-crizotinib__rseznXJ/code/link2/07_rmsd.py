import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

def ad4_element(t):
    if t.startswith('H'): return None
    if t in ('Cl','Br','Si'): return t[:2]
    if t=='A': return 'C'
    return t[0]

def pdbqt_coords(path):
    coords=[]; els=[]
    for ln in open(path):
        if ln.startswith('ENDMDL'): break
        if ln.startswith(('ATOM','HETATM')):
            t=ln[77:79].strip(); el=ad4_element(t)
            if el is None: continue
            coords.append([float(ln[30:38]),float(ln[38:46]),float(ln[46:54])]); els.append(el)
    return np.array(coords), np.array(els)

def native_coords(pdb, resname, chains):
    coords=[]; els=[]
    for ln in open(pdb):
        if ln.startswith('HETATM') and ln[17:20].strip()==resname and ln[21] in chains:
            el=ln[76:78].strip()
            if not el or el.startswith('H'): continue
            coords.append([float(ln[30:38]),float(ln[38:46]),float(ln[46:54])]); els.append(el)
    return np.array(coords), np.array(els)

def sym_rmsd_subset(dock, dock_el, nat, nat_el):
    # match every native atom to a distinct docked atom of same element; RMSD over native atoms
    cost=np.full((len(nat),len(dock)), 1e6)
    for el in set(nat_el):
        i_n=np.where(nat_el==el)[0]; i_d=np.where(dock_el==el)[0]
        if len(i_d)<len(i_n): return None
        D=cdist(nat[i_n], dock[i_d])
        for ii,jj in np.ndindex(D.shape): cost[i_n[ii], i_d[jj]]=D[ii,jj]
    r,c=linear_sum_assignment(cost)
    return np.sqrt(((dock[c]-nat[r])**2).sum(axis=1).mean()), len(r)

jobs=[
 ('CB839 redock 5HL1','/app/analysis/link2/docking/CB839_redock5HL1.pdbqt','/app/data/raw/pdb/5HL1.pdb','63J',['A']),
 ('BPTES redock 3VOZ','/app/analysis/link2/docking/BPTES__3VOZ_A__allo3VOZ.pdbqt','/app/data/raw/pdb/3VOZ.pdb','04A',['A']),
 ('DON redock 4O7D','/app/analysis/link2/docking/DON__4O7D_A__cat4O7D.pdbqt','/app/data/raw/pdb/4O7D.pdb','ONL',['A'])]
for name,dk,pdb,res,ch in jobs:
    dc,de=pdbqt_coords(dk); nc,ne=native_coords(pdb,res,ch)
    out=sym_rmsd_subset(dc,de,nc,ne)
    print(f'{name}: docked heavy={len(dc)} native modeled={len(nc)} matched-RMSD={out[0]:.2f} Å over {out[1]} atoms' if out else f'{name}: element mismatch')
