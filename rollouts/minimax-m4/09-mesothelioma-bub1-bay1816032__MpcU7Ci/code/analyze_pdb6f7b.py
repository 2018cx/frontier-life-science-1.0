from Bio.PDB import PDBParser, MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa
import numpy as np, json, math, os
pdb='/app/analysis/6F7B.pdb.dat'; cif='/app/analysis/6F7B.cif.dat'
parser=PDBParser(QUIET=True); s=parser.get_structure('6F7B',pdb)
model=s[0]
print('models',len(s),'chains',[(c.id,len(list(c.get_residues()))) for c in model])
lig=[]
for c in model:
 for r in c:
  if r.id[0] not in (' ','W') and r.resname not in ('HOH',):
   lig.append((c.id,r))
print('nonpoly residues',[(c,r.id,r.resname,len(list(r.get_atoms()))) for c,r in lig])
# ligand CVQ
ligres=[r for c,r in lig if r.resname=='CVQ'][0]
atoms=list(ligres.get_atoms()); print('lig atoms',len(atoms),[(a.name,a.element) for a in atoms])
coords=np.array([a.coord for a in atoms]); print('ligand centroid',coords.mean(axis=0),'bbox',coords.min(axis=0),coords.max(axis=0))
# all protein atoms, distances to ligand
prot=[]
for c in model:
 for r in c:
  if r.id[0]==' ' and is_aa(r,standard=False):
   for a in r: prot.append((c,r,a))
ns=NeighborSearch([a for _,_,a in prot])
near=[]
for a in atoms:
 for b in ns.search(a.coord,5.0):
  # find residue
  for c,r,aa in prot:
   if aa is b:
    near.append((a.name,r.resname,r.id[1],c.id,aa.name,float(np.linalg.norm(a.coord-b.coord)),a.element,b.element)); break
# unique sorted
near=sorted(set(near),key=lambda x:x[5])
print('\ncontacts <=5A',len(near))
for x in near[:100]: print(x)
# H-bond-like N/O contacts <=3.5A
hb=[x for x in near if x[5]<=3.5 and x[6] in ('N','O') and x[7] in ('N','O')]
print('\nN/O contacts <=3.5',len(hb))
for x in hb: print(x)
# distances from ligand to key residues
for resn,resi in [('LYS',821),('ASP',946),('GLU',828),('MET',850),('LYS',820),('THR',823),('ASN',836),('LEU',836)]:
 for c,r,a in prot:
  if r.resname==resn and r.id[1]==resi:
   d=min(float(np.linalg.norm(a.coord-l.coord)) for l in atoms)
   print(resn,resi,c.id,'min dist',d)
# ligand atom coords and residue identity
print('\nligand atom table')
for a in atoms: print(a.name,a.element,tuple(a.coord),a.get_occupancy(),a.get_bfactor())
# protein sequence around chain
for c in model:
 seq=[]
 for r in c:
  if r.id[0]==' ': seq.append((r.id[1],r.resname))
 print('chain',c.id,'first/last',seq[:5],seq[-5:])
