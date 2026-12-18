import json, math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import PDBParser, NeighborSearch, ShrakeRupley
p='/app/data/pdb/1N8Z.pdb'
structure=PDBParser(QUIET=True).get_structure('1n8z',p)[0]
print('MODEL_CHAINS',[(c.id,len(list(c.get_residues()))) for c in structure])
print('SEQRES')
for l in open(p):
 if l.startswith('SEQRES'): print(l.strip())
atoms=[a for a in structure.get_atoms() if a.element!='H' and a.parent.id[0]==' ']
chains={c.id:[a for a in c.get_atoms() if a.element!='H'] for c in structure}
by_res={k:r for ch in structure for r in ch if r.id[0]==' ' for k in [(ch.id,r.id[1])]}
print('ATOMS', {k:len(v) for k,v in chains.items()})

print('RESIDUE_RANGES')
for cid in structure.child_dict:
 nums=[r.id[1] for r in structure[cid] if r.id[0]==' ']
 print(cid,min(nums),max(nums),len(nums))
# Compare antibody chains against receptor and one another; heavy atoms only.
for x,y,cutoff in [('A','C',4.5),('B','C',4.5),('A','B',4.5)]:
 ns=NeighborSearch(atoms);pairs=ns.search(cutoff,'r') if False else None
 coords1=np.array([a.coord for a in chains[x]]);coords2=np.array([a.coord for a in chains[y]])
 tree=cKDTree(coords2);pairs=tree.query_ball_point(coords1,cutoff)
 contacts=[];resA=set();resB=set();bycontact=defaultdict(float)
 for i,ii in enumerate(pairs):
  for j in ii:
   a=chains[x][i];b=chains[y][j]
   if a.parent.id[0]!=' ' or b.parent.id[0]!=' ':continue
   d=np.linalg.norm(a.coord-b.coord)
   contacts.append((d,a,b));resA.add(a.parent.id);resB.add(b.parent.id);bycontact[(a.parent.id,b.parent.id)]+=1
 print('CONTACT',x,y,'cutoff',cutoff,'atomic_contacts',len(contacts),'antibody_residues',len(resA),'receptor_residues',len(resB),'minimum_A',min(d for d,a,b in contacts))
 if x=='A' and y=='C':
  print('LIGHT_EPITOPE',[(r[1],by_res[('C',r[1])].resname) for r in sorted(resB)])
  print('LIGHT_PARATOPE',[(r[1],by_res[('A',r[1])].resname) for r in sorted(resA)])
 if x=='B' and y=='C':
  print('HEAVY_EPITOPE',[(r[1],by_res[('C',r[1])].resname) for r in sorted(resB)])
  print('HEAVY_PARATOPE',[(r[1],by_res[('B',r[1])].resname) for r in sorted(resA)])
# Each complete C receptor is one monomer; buried antibody area and receptor area from isolated vs complex.
sr=ShrakeRupley(probe_radius=1.4,n_points=300)
def copy_chain_residues(chid, numbers=None):
 target_chains=[]
 for ch in structure:
  if ch.id not in chid:continue
  for residue in ch:
   if residue.id[0]!=' ':continue
   if numbers is not None and residue.id[1] not in numbers:continue
   target_chains.append(residue.copy())
 return target_chains
# Compute receptor burial due to A and B separately from an atom subset.
# Shrake-Rupley uses whole parent chains, so give each comparison a minimal model.
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure
for cid in ['C','A','B']:
 contact_target='C' if cid=='C' else 'AB'
 target_chains=copy_chain_residues([cid])
 partners=copy_chain_residues(list('ABC'))
 # calculate isolated SASA of only target chain and complex of target + partner chains
 model=Model(0)
 for r in target_chains:model.add(r)
 model_buried=Model(1)
 for r in copy_chain_residues(list('ABC')):model_buried.add(r)
 sr.compute(model,level='A');sr.compute(model_buried,level='A')
 isolated={ (a.parent.parent.id,a.parent.id[1],a.parent.id[2],a.id):a.sasa for a in model.get_atoms() if a.element!='H'}
 complex_sasa={ (a.parent.parent.id,a.parent.id[1],a.parent.id[2],a.id):a.sasa for a in model_buried.get_atoms() if a.element!='H'}
 vals=list(isolated)
 # in full complex C loses to both Fab; AB loses both each other's inner interface and C
 rs=defaultdict(float)
 for k in vals:
  buried=isolated[k]-complex_sasa.get(k,0)
  if buried>0:rs[(k[1],k[2])]+=buried
 print('BURIED_CHAIN_ANY_PARTNER',cid,'area_A2',round(sum(rs.values()),2),'residues_gt_1A2',sum(v>1 for v in rs.values()),flush=True)
 print('BURIED_RESIDUES',cid,[(k[0],by_res[(cid,k[0])].resname,round(v,2)) for k,v in sorted(rs.items()) if v>1],flush=True)
