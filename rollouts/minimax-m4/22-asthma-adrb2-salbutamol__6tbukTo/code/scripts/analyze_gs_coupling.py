#!/usr/bin/env python3
import numpy as np,pandas as pd
from Bio.PDB import MMCIFParser
for pid in ['7DHI','7DHR']:
 model=MMCIFParser(QUIET=True).get_structure(pid,f'analysis/raw/{pid}.cif')[0]
 R=model['R']; A=model['A']
 rr=[r for r in R if r.id[0]==' ']; ar=[r for r in A if r.id[0]==' ']
 rows=[]
 for r1 in rr:
  for r2 in ar:
   d=min(np.linalg.norm(a.coord-b.coord) for a in r1.get_atoms() if a.element!='H' for b in r2.get_atoms() if b.element!='H')
   if d<=4.5: rows.append((f'{r1.resname}{r1.id[1]}',f'{r2.resname}{r2.id[1]}',d))
 df=pd.DataFrame(rows,columns=['receptor_residue','Gs_alpha_residue','min_distance_A'])
 df.to_csv(f'analysis/results/{pid}_ADRB2_Gs_alpha_contacts.csv',index=False)
 print(pid,'receptor-Gsalpha residue contacts <=4.5A',len(df),'unique receptor',df.receptor_residue.nunique(),'unique Gs',df.Gs_alpha_residue.nunique())
 print(df.sort_values('min_distance_A').head(30).to_string(index=False))
