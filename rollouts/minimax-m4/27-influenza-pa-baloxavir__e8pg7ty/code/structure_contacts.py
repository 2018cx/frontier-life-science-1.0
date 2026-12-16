#!/usr/bin/env python3
"""Coordinate-level analysis of baloxavir acid (E4Z) complexes.
No literature annotations are used: all contacts are calculated from deposited PDB coordinates."""
import math, json, csv, sys
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from Bio.Data.IUPACData import protein_letters_3to1

PDB_IDS=['6FS6','6FS7','6FS8','6FS9','7K0W','7KAF','7KBC','8T5V','8T5W']
parser=PDBParser(QUIET=True)
AA3={k.upper():v for k,v in protein_letters_3to1.items()}

def atom_key(a):
    return (a.get_parent().id[1], a.get_name().strip(), a.get_altloc())

def heavy_atoms(res):
    out=[]
    for a in res:
        if a.element=='H': continue
        alt=a.get_altloc()
        if alt not in (' ','A'): continue
        out.append(a)
    return out

def dist(a,b):
    return float(np.linalg.norm(a.coord-b.coord))

rows=[]; pair_rows=[]; metal_rows=[]; pocket_rows=[]
for pid in PDB_IDS:
    structure=parser.get_structure(pid,f'rcsb/pdb/{pid}.pdb')
    model=next(structure.get_models())
    for chain in model:
        proteins=[r for r in chain if r.id[0]==' ' and r.resname in AA3]
        ligands=[r for r in chain if r.resname=='E4Z']
        metals=[r for r in chain if r.resname=='MN']
        if not proteins or not ligands: continue
        p_atoms=[]
        for r in proteins:
            for a in heavy_atoms(r): p_atoms.append((r,a))
        for lig in ligands:
            l_atoms=heavy_atoms(lig)
            # classify ligand copy by nearest metal
            mdist=[]
            for m in metals:
                for ma in heavy_atoms(m):
                    for la in l_atoms:
                        mdist.append((dist(la,ma),m.id[1],la.get_name().strip(),ma.get_name().strip()))
            mdist.sort()
            active=bool(mdist and mdist[0][0] <= 3.0)
            # residue contacts
            byres={}
            for r,a in p_atoms:
                best=None
                for la in l_atoms:
                    d=dist(a,la)
                    if best is None or d<best[0]: best=(d,a.get_name().strip(),la.get_name().strip())
                if best[0] <= 5.0:
                    byres.setdefault(r.id[1],[]).append((best[0],r,a,best[1],best[2]))
            for pos,vals in sorted(byres.items()):
                vals.sort(key=lambda x:x[0]); d,r,a,pa,la=vals[0]
                resname=r.resname; aa=AA3[resname]
                row=dict(pdb=pid,chain=chain.id,ligand_resid=lig.id[1],active_site_ligand=active,
                         residue=pos,aa=aa,min_distance_A=round(d,3),protein_atom=pa,ligand_atom=la,
                         n_atom_pairs_le_4A=sum(1 for rr,aa_ in p_atoms if rr.id[1]==pos for l_ in l_atoms if dist(aa_,l_)<=4.0),
                         n_atom_pairs_le_5A=sum(1 for rr,aa_ in p_atoms if rr.id[1]==pos for l_ in l_atoms if dist(aa_,l_)<=5.0))
                pocket_rows.append(row)
            # all atom pairs <=4A
            for r,a in p_atoms:
                for la in l_atoms:
                    d=dist(a,la)
                    if d<=4.0:
                        pair_rows.append(dict(pdb=pid,chain=chain.id,ligand_resid=lig.id[1],active_site_ligand=active,
                            residue=r.id[1],aa=AA3[r.resname],protein_atom=a.get_name().strip(),ligand_atom=la.get_name().strip(),distance_A=round(d,3)))
            # metal contacts to ligand and protein
            for m in metals:
                for ma in heavy_atoms(m):
                    near=[]
                    for la in l_atoms:
                        d=dist(la,ma)
                        if d<=3.2: near.append(('ligand',lig.id[1],la.get_name().strip(),round(d,3)))
                    for r,a in p_atoms:
                        d=dist(a,ma)
                        if d<=3.2: near.append(('protein',r.id[1],a.get_name().strip(),round(d,3)))
                    metal_rows.append(dict(pdb=pid,chain=chain.id,ligand_resid=lig.id[1],metal_resid=m.id[1],
                        active_site_ligand=active,neighbors=json.dumps(near)))
            rows.append(dict(pdb=pid,chain=chain.id,ligand_resid=lig.id[1],active_site_ligand=active,
                n_ligand_heavy_atoms=len(l_atoms),n_pocket_residues_le_4A=sum(1 for x in pocket_rows if x['pdb']==pid and x['chain']==chain.id and x['ligand_resid']==lig.id[1] and x['min_distance_A']<=4.0),
                n_pocket_residues_le_5A=sum(1 for x in pocket_rows if x['pdb']==pid and x['chain']==chain.id and x['ligand_resid']==lig.id[1] and x['min_distance_A']<=5.0),
                nearest_metal_A=round(mdist[0][0],3) if mdist else None, nearest_metal_resid=mdist[0][1] if mdist else None,
                nearest_ligand_atom=mdist[0][2] if mdist else None))

for name,data in [('structure_summary',rows),('pocket_residues',pocket_rows),('atom_pairs_le4A',pair_rows),('metal_contacts',metal_rows)]:
    with open(f'structure_{name}.tsv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(data)
print('summary rows',len(rows),'pocket rows',len(pocket_rows),'pairs',len(pair_rows),'metal rows',len(metal_rows))
