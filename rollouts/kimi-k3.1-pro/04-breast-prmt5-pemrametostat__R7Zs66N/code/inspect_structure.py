from Bio.PDB import MMCIFParser
from pathlib import Path
import json,numpy as np
s=MMCIFParser(QUIET=True).get_structure('9mgl','/app/analysis/structure_9mgl/9MGL.cif')
m=s[0]
for ch in m:
 for r in ch:
  if r.id[0].startswith('H_') and r.resname not in ['HOH','SO4','EDO','PEG']:
   print('LIGAND',ch.id,r.resname,r.id,'atoms',len(r))
   for a in r: print(a.name,tuple(round(v,3) for v in a.coord))
   contact=[]
   for each in m:
    for rr in each:
     for at in rr:
      if at.element!='H' and at.parent!=r:
       dist=np.linalg.norm(at.coord-r.center_of_mass())
       if dist<12:contact.append((each.id,rr.resname,rr.id[1],round(dist,1)))
   print('NEAR',sorted(set(contact)))
print('CHAIN SEQ')
for eid in [1,2]:
 d=requests=None
 import requests as req
 r=req.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/9MGL/{eid}',timeout=45)
 print(eid,r.status_code,r.json().get('rcsb_polymer_entity',{}).get('pdbx_description'),r.json().get('entity_poly',{}).get('pdbx_seq_one_letter_code'))
