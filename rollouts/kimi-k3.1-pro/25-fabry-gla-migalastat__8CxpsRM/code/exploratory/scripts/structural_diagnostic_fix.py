import gemmi,pandas as pd,numpy as np
from pathlib import Path
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
s=gemmi.read_structure(str(RAW/'3S5Y.cif'));s.setup_entities();m=s[0]
print('model altloc counts',[(ch.name,[(a.name,a.altloc) for r in ch for a in r][:10]) for ch in m if ch.name in ['A','B','H','K']])
for ch in m:
 for r in ch:
  if r.name=='DGJ':
   print('ligand residue reference',ch.name,r.name,r.seqid.num,r)
   for a in r:
    print(a,a.name,a.element.name)
   print(type(r[0]) if False else rr)
   break
# rigid transformation shift current values correct obvious expected nonpocket same chain bounds
for p in DER.glob('*shift*'):print('shift file',p, pd.read_csv(p).head(3).to_dict())
# shell the polar contact parser enumerate exact all positions atom name but not changing indexing
for ch in m:
 for r in ch:
  if r.name=='DGJ' and ch.name=='A':
   for la in r:
    if la.element.name in ['O','N']:
     nearest=[]
     for pr in m['A']:
      if pr.entity_type.name!='Polymer':continue
      for pa in pr:
       if pa.element.name in ['O','N']:
        ds=float(la.pos.dist(pa.pos))
        if ds<=3.5:nearest.append((la.name,pr.name,pr.seqid.num,pa.name,round(ds,3)))
     print('local contact',nearest)
