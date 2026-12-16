#!/usr/bin/env python3
import csv
import numpy as np
from Bio.PDB import PDBParser
from Bio.Data.IUPACData import protein_letters_3to1
AA3={k.upper():v for k,v in protein_letters_3to1.items()}
parser=PDBParser(QUIET=True)
ids=['6FS6','6FS7','6FS8','6FS9','7K0W','7KAF','7KBC','8T5V','8T5W']
def heavy(res):
 return [a for a in res if a.element!='H' and a.get_altloc() in (' ','A')]
def d(a,b): return float(np.linalg.norm(a.coord-b.coord))
rows=[]
for pid in ids:
 s=parser.get_structure(pid,f'rcsb/pdb/{pid}.pdb'); model=next(s.get_models())
 for ch in model:
  prot=[r for r in ch if r.id[0]==' ' and r.resname in AA3]
  ligs=[r for r in ch if r.resname=='E4Z']; metals=[r for r in ch if r.resname=='MN']; waters=[r for r in ch if r.resname=='HOH']
  for lig in ligs:
   la=heavy(lig)
   # active if any ligand-metal <=3A
   if not any(d(a,b)<=3 for m in metals for b in heavy(m) for a in la): continue
   for w in waters:
    wa=heavy(w)
    if not wa: continue
    ld=min(d(a,b) for a in wa for b in la)
    if ld>3.5: continue
    pr=[]
    for r in prot:
      ra=heavy(r)
      if not ra: continue
      pd=min(d(a,b) for a in ra for b in wa)
      if pd<=3.5: pr.append(f'{AA3[r.resname]}{r.id[1]}:{pd:.2f}')
    md=[]
    for m in metals:
      x=min(d(a,b) for a in heavy(m) for b in wa)
      if x<=3.5: md.append(f'MN{m.id[1]}:{x:.2f}')
    rows.append(dict(pdb=pid,chain=ch.id,ligand_resid=lig.id[1],water_resid=w.id[1],water_ligand_A=round(ld,3),protein_neighbors=';'.join(pr),metal_neighbors=';'.join(md)))
with open('structure_water_bridges.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
print('rows',len(rows))
