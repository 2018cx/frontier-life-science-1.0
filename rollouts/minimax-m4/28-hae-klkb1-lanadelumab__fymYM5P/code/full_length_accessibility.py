#!/usr/bin/env python3
"""Prediction: test whether apple domains in full-length KLKB1 structures
sterically obstruct the crystallographic lanadelumab pose."""
import numpy as np,pandas as pd
from Bio.PDB import PDBParser,Superimposer
ROOT='/app/analysis';parser=PDBParser(QUIET=True)
def std(ch):return [r for r in ch if r.id[0]==' ']
def atoms(ch):return [(r,a) for r in std(ch) for a in r.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']
def cdist(a,b):return np.sqrt(((a[:,None,:]-b[None,:,:])**2).sum(axis=2))
rows=[]
for pdb,offset,state in [('6O1G',0,'active_full_length'),('6I44',19,'zymogen_prekallikrein')]:
 ref=parser.get_structure('4OGY',f'{ROOT}/4OGY.pdb')[0];tar=parser.get_structure(pdb,f'{ROOT}/rcsb_cascade/{pdb}.pdb')[0]
 fixed=[];moving=[];n=0
 for r in std(tar['A']):
  up=r.id[1]+offset
  if up<391 or 'CA' not in r:continue
  q=[x for x in std(ref['A']) if x.id[1]==up and 'CA' in x]
  if q:fixed.append(q[0]['CA']);moving.append(r['CA']);n+=1
 sup=Superimposer();sup.set_atoms(fixed,moving);sup.apply(tar)
 apple=[(r,a) for r,a in atoms(tar['A']) if r.id[1]+offset<391]
 protease=[(r,a) for r,a in atoms(tar['A']) if r.id[1]+offset>=391]
 ab=atoms(ref['H'])+atoms(ref['L'])
 for label,part in [('apple_domains',apple),('protease_domain',protease)]:
  x=np.array([a.coord for _,a in part]);y=np.array([a.coord for _,a in ab]);d=cdist(y,x)
  rows.append(dict(structure=pdb,state=state,part=label,protease_ca_rmsd=float(sup.rms),aligned_ca=n,min_distance=float(d.min()),antibody_atom_pairs_lt_2A=int((d<2).sum()),antibody_atom_pairs_lt_3A=int((d<3).sum()),antibody_atom_pairs_lt_4p5A=int((d<4.5).sum()),part_residues_within_4p5=len(set(r.id for i,(r,a) in enumerate(part) if d[:,i].min()<4.5))))
d=pd.DataFrame(rows);d.to_csv(f'{ROOT}/tables/full_length_accessibility.tsv',sep='\t',index=False);print(d.to_string(index=False))
