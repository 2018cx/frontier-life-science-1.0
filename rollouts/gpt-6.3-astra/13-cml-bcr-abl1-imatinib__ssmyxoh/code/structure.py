from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
import numpy as np
from scipy.spatial.distance import cdist
for fn in ['1IEP','2HYY']:
 s=PDBParser(QUIET=True).get_structure(fn,f'/app/analysis/{fn}.pdb')
 print('\n',fn)
 for ch in s[0]:
  lig=[r for r in ch if r.resname in ['STI','IMN']]
  if not lig: continue
  print('chain',ch.id,'ligands',[(r.resname,r.id) for r in lig])
  l=lig[0]; la=np.array([a.coord for a in l if a.element not in ['H','D']])
  res=[]
  for r in ch:
   if not is_aa(r, standard=False) or r==l: continue
   aa=[a for a in r if a.element not in ['H','D']]
   if not aa: continue
   d=cdist(la,np.array([a.coord for a in aa])).min()
   if d<4.0: res.append((d,r.id[1],r.resname))
  print('close residues <4 A:',sorted(res))
  seq=[(r.id[1],r.resname) for r in ch if is_aa(r,standard=False)]
  print('DFG residues:',[(n,a) for n,a in seq if a in ['ASP','PHE','GLY'] and n in range(380,410)])
