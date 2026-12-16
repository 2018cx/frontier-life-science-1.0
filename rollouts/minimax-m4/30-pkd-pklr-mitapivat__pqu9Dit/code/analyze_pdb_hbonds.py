#!/usr/bin/env python3
from Bio.PDB import PDBParser
import math,csv,os,json
base='/app/data/raw/pdb'; parser=PDBParser(QUIET=True); rows=[]
for sid in ['9WDQ','9WDR','9WDT','9WDO','8XFD','14CK']:
 s=parser.get_structure(sid,f'{base}/{sid}.pdb'); m=next(iter(s))
 for c in m:
  for lig in [r for r in c if r.resname.strip()=='WV2']:
   la=[a for a in lig if a.element!='H']
   for c2 in m:
    for r in c2:
     if r.id[0].strip()!='' or r.resname.strip() in ('HOH','WV2'): continue
     for a in r:
      if a.element not in ('N','O','S'): continue
      for b in la:
       if b.element not in ('N','O','S'): continue
       d=math.dist(a.coord,b.coord)
       if d<=3.5:
        rows.append({'entry':sid,'ligand_chain':c.id,'ligand_resseq':lig.id[1],'protein_chain':c2.id,'protein_resname':r.resname.strip(),'protein_resid':r.id[1],'protein_atom':a.name,'ligand_atom':b.name,'distance_A':d})
for r in rows: print(r)
with open('/app/analysis/tables/pdb_polar_contacts.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
