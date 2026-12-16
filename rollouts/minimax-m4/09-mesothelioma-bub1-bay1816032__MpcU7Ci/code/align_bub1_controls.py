from Bio.PDB import PDBParser,Superimposer
from Bio.PDB.Polypeptide import is_aa
import numpy as np, json
parser=PDBParser(QUIET=True)
def chain_res(path,chain_id=None):
 s=parser.get_structure(path,path); model=s[0]
 if chain_id is None: chain_id=next(iter(model)).id
 c=model[chain_id]
 return s,c
# inspect
for acc in ['4QPM','4R8Q','5DMZ','6F7B']:
 s=parser.get_structure(acc,f'{acc}.pdb' if acc!='6F7B' else '6F7B.pdb.dat'); m=s[0]
 print(acc,[(c.id,len([r for r in c if r.id[0]==' ']),[(r.resname,r.id[1]) for r in c if r.id[0]!=' '][:8]) for c in m])
# align 6F7B chain A to controls chain A using common residue numbers
s6,c6=chain_res('6F7B.pdb.dat','A')
res6={r.id[1]:r for r in c6 if r.id[0]==' ' and 'CA' in r}
out={}
for acc in ['4QPM','4R8Q','5DMZ']:
 s,c=chain_res(f'{acc}.pdb','A')
 res={r.id[1]:r for r in c if r.id[0]==' ' and 'CA' in r}
 common=sorted(set(res6)&set(res)); print('\n',acc,'common',len(common),common[:3],common[-3:])
 fixed=[res6[i]['CA'] for i in common]; moving=[res[i]['CA'] for i in common]
 sup=Superimposer(); sup.set_atoms(moving,fixed); rms=sup.rms  # transform 6F7B (moving) onto control (fixed)
 print('CA RMSD',rms)
 # transform 6F7B ligand coords to control frame
 lig6=[r for r in c6 if r.resname=='CVQ'][0]; lcoords=np.array([a.coord for a in lig6.get_atoms()])
 # apply rotation/translation to coords
 rot,tran=sup.rotran
 ltrans=lcoords@rot+tran
 # control ADP coords
 adps=[]
 for ch in s[0]:
  for r in ch:
   if r.resname=='ADP': adps.append(np.array([a.coord for a in r.get_atoms()]))
 print('ADP ligands',len(adps))
 for j,ad in enumerate(adps):
  # min distance between any atoms / centroid
  dmin=np.min(np.linalg.norm(ltrans[:,None,:]-ad[None,:,:],axis=2)); cent=np.linalg.norm(ltrans.mean(axis=0)-ad.mean(axis=0))
  # atom overlap within 2A
  nover=int((np.min(np.linalg.norm(ltrans[:,None,:]-ad[None,:,:],axis=2),axis=1)<2.0).sum())
  print('ADP',j,'centroid dist',cent,'min atom dist',dmin,'CVQ atoms within 2A',nover)
  out[f'{acc}_ADP{j}']={'ca_rmsd':float(rms),'centroid_distance_A':float(cent),'min_atom_distance_A':float(dmin),'cvq_atoms_within_2A':nover}
# Save transformed ligand coordinates maybe
json.dump(out,open('bub1_control_alignment.json','w'),indent=1)
print(out)
