from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial.distance import cdist
import numpy as np
s=MMCIFParser(QUIET=True).get_structure('x','/app/analysis/6WGL.cif')[0]
for c in s:
 for r in list(c):
  if r.id[0]==' ': pass
print('chains',[(c.id,len([r for r in c if is_aa(r)])) for c in s])
# receptor C; antibody A/B presumably
for ab in ['A','B']:
 pairs=[]
 for r1 in s[ab]:
  if not is_aa(r1): continue
  a=[x for x in r1 if x.element not in ['H','D']]
  for r2 in s['C']:
   if not is_aa(r2): continue
   b=[x for x in r2 if x.element not in ['H','D']]
   if not a or not b: continue
   d=cdist([x.coord for x in a],[x.coord for x in b]).min()
   if d<5: pairs.append((r1.id[1],r1.resname,r2.id[1],r2.resname,d))
 print(ab,'residue-pairs <5A',len(pairs),'ab residues',len(set(x[0] for x in pairs)),'receptor residues',len(set(x[2] for x in pairs)))
 print('receptor', sorted(set((x[2],x[3]) for x in pairs)))
 print('min',min(x[-1] for x in pairs))
