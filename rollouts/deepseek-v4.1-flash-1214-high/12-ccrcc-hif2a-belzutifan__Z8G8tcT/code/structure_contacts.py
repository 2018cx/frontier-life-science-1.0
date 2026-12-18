from Bio.PDB import MMCIFParser
from Bio.Data.PDBData import protein_letters_3to1
import math, json
p=MMCIFParser(QUIET=True).get_structure('7W80','/app/analysis/data/7W80.cif')
model=next(p.get_models())
# find ligand
ligs=[]
for chain in model:
  for res in chain:
    if res.get_resname()=='72Q':
      ligs.append((chain.id,res))
print('ligands',[(c,r.id) for c,r in ligs])
for lc,lr in ligs:
  lat=[a for a in lr if a.element!='H']
  print('ligand atoms',len(lat),'bbox')
  close=[]
  per={}
  for chain in model:
    for res in chain:
      if res.id[0].strip(): continue
      aa=protein_letters_3to1.get(res.get_resname(),'?')
      best=999
      pairs=[]
      for a in res:
        if a.element=='H': continue
        for b in lat:
          d=a-b
          if d<best: best=d
          if d<=4.0: pairs.append((a.name,b.name,d))
      if pairs:
        per[(chain.id,res.id[1],res.id[2].strip(),aa)]={'min':best,'pairs':pairs}
  contacts=[(k,v['min'],len(v['pairs']),min(x[2] for x in v['pairs'])) for k,v in per.items()]
  contacts.sort(key=lambda x:x[1])
  print('contact residues <=4A',len(contacts))
  for k,mnp,npairs,mind in contacts:
    print(k,'min_surface',round(mnp,3),'pairs',npairs,'min_any',round(mind,3))
  # atom pairs <=3.5 and hetero N/O close
  print('short polar atom pairs <=3.6A')
  ps=[]
  for chain in model:
    for res in chain:
      if res.id[0].strip(): continue
      for a in res:
        if a.element not in ['N','O','S']: continue
        for b in lat:
          if b.element not in ['N','O','S','F']: continue
          d=a-b
          if d<=3.6: ps.append((d,chain.id,res.id[1],res.get_resname(),a.name,b.name,b.element))
  for x in sorted(ps): print(tuple(round(y,3) if isinstance(y,float) else y for y in x))
