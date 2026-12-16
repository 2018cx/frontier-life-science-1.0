import json,gemmi,glob,collections,os
from rdkit import Chem
ids=[x['id'] for x in json.load(open('ctss'))['uniProtKBCrossReferences'] if x['database']=='PDB'];m=Chem.MolFromMolFile('ril.sdf');target=collections.Counter(a.GetSymbol() for a in m.GetAtoms());print(target);counts=collections.Counter();hits=[]
for k in ids:
 s=gemmi.read_structure(glob.glob('pdb/'+k+'.*')[0]);assert len(s[0])>0
 for c in s[0]:
  for r in c:
   if r.het_flag=='H' and not r.is_water():
    el=collections.Counter(a.element.name for a in r if not a.is_hydrogen() and a.altloc in ['\x00','A']);counts[r.name]+=1
    if el==target:hits.append((k,r.name))
print('entries',len(ids),'components',len(counts),'hits',hits,counts)
