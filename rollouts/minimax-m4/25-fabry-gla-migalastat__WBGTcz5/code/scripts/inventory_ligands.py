#!/usr/bin/env python3
from Bio.PDB.MMCIFParser import MMCIFParser
import numpy as np,glob,os,pandas as pd
parser=MMCIFParser(QUIET=True)
rows=[]
for p in sorted(glob.glob('/app/analysis/raw/rcsb_cif/*.cif')):
 eid=os.path.basename(p)[:-4]
 s=parser.get_structure(eid,p); m=s[0]
 proteins=[r for r in m.get_residues() if r.id[0]==' ']
 for chain in m:
  for r in chain:
   if r.id[0]==' ' or r.resname=='HOH': continue
   atoms=[a for a in r.get_atoms() if a.element!='H']
   if not atoms: continue
   d170=[]; d231=[]
   for pr in proteins:
    if pr.id[1] in (170,231):
     for pa in pr.get_atoms():
      if pa.element=='H': continue
      for a in atoms:
       d=float(np.linalg.norm(a.coord-pa.coord))
       (d170 if pr.id[1]==170 else d231).append(d)
   rows.append(dict(entry=eid,chain=chain.id,resid=r.id[1],resname=r.resname,
      min_to_D170=min(d170) if d170 else None,min_to_D231=min(d231) if d231 else None,
      active_site_8A=bool(d170 and min(d170)<=8 and d231 and min(d231)<=8)))
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/results/structure_ligand_inventory.tsv',sep='\t',index=False)
print(df[df.active_site_8A].to_string(index=False))
