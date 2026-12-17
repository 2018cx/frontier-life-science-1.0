from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist
import numpy as np
for pdb, receptor_chains in [('7dhi',['R']),('6h7m',['A','B']),('2y04',['A','B'])]:
 p=f'/app/analysis/discovery/pdb_{pdb}.cif'
 s=MMCIFParser(QUIET=True).get_structure(pdb,p)
 model=s[0]
 print('\nPDB',pdb)
 for ch in receptor_chains:
  if ch not in model: continue
  rec=model[ch]
  ligands=[res for c in model for res in c if res.resname=='68H']
  # select ligand from same chain for 7DHI; match by spatial proximity for beta1 complexes
  lig=min(ligands,key=lambda res:min(np.linalg.norm(a.coord-b.coord) for a in res if a.element!='H' for b in rec.get_atoms() if b.element!='H'))
  la=[a for a in lig if a.element!='H']; ra=[a for a in rec.get_atoms() if a.element!='H' and a.get_parent() is not lig]
  d=cdist(np.array([a.coord for a in la]),np.array([a.coord for a in ra]))
  pairs=np.argwhere(d<4.0)
  mins={}
  for i,j in np.argwhere(d<5.0):
   r=ra[j].get_parent(); key=(r.resname,r.id[1]); mins[key]=min(mins.get(key,999),d[i,j])
  top=sorted(mins.items(),key=lambda x:x[1])
  occ=sorted(set(round(float(a.occupancy or 0),3) for a in la))
  print('chain',ch,'ligand chain/pos',lig.get_parent().id,lig.id[1],'heavy ligand atoms',len(la),'occupancy',occ,'receptor heavy atoms',len(ra))
  print('ligand-receptor heavy atom pairs <4A',len(pairs),'unique receptor residues <5A',len(mins))
  print('residue minimum distances <5A',[(f'{k[0]}{k[1]}',round(v,2)) for k,v in top])
