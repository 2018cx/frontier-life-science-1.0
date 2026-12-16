import shlex,numpy as np
from rdkit import Chem
from rdkit.Chem import inchi
from scipy.spatial.transform import Rotation
# Read CCD atom rows and actual crystal coordinates by atom name
atoms=[];bonds=[];crystal={}
lines=open('/app/analysis/downloads/pdb/A1BLM.cif').read().splitlines()
for line in lines:
 t=shlex.split(line)
 if len(t)>=20 and t[0]=='A1BLM':
  atoms.append((t[1],t[3]))
 elif len(t)>=7 and t[0]=='A1BLM' and t[3] in ('SING','DOUB','TRIP','AROM'):
  bonds.append(tuple(t[1:5]))
for l in open('/app/analysis/downloads/pdb/9MGL.cif'):
 if l.startswith('HETATM '):
  f=shlex.split(l)
  if f[5]=='A1BLM':crystal[f[3]]=(float(f[10]),float(f[11]),float(f[12]))
# build actual graph with CCD bond orders
rw=Chem.RWMol()
idx={}
for name,el in atoms:
 a=Chem.Atom(el.title());a.SetNoImplicit(True);idx[name]=rw.AddAtom(a)
bo={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}
for n1,n2,order,ar in bonds:
 rw.AddBond(idx[n1],idx[n2],bo[order])
 if ar=='Y':rw.GetAtomWithIdx(idx[n1]).SetIsAromatic(True);rw.GetAtomWithIdx(idx[n2]).SetIsAromatic(True)
conf=Chem.Conformer(len(atoms));conf.Set3D(True)
for name,el in atoms:conf.SetAtomPosition(idx[name],crystal[name])
actual=rw.GetMol();actual.AddConformer(conf)
Chem.SanitizeMol(actual)
Chem.AssignStereochemistryFrom3D(actual)
ideal=Chem.SDMolSupplier('/app/analysis/downloads/pdb/A1BLM_ideal.sdf',removeHs=False)[0]
# map actual atoms onto ideal by graph identity and choose the symmetry-consistent pose fit
matches=ideal.GetSubstructMatches(actual,uniquify=False,useChirality=False,maxMatches=1000)
print('full_graph_matches',len(matches))
assert matches
target=np.array(ideal.GetConformer().GetPositions())
best=None
for m in matches:
 actual_arr=np.array([crystal[atoms[m[j]][0]] for j in range(actual.GetNumAtoms())])
 A=actual_arr-actual_arr.mean(0);B=target-target.mean(0)
 R=Rotation.align_vectors(B,A)[0].as_matrix();Af=A@R.T
 rms=float(np.sqrt(np.mean(np.sum((Af-B)**2,axis=1))))
 if best is None or rms<best[0]:best=(rms,actual_arr)
rms,actual_arr=best
print('atoms',len(atoms),'RMSD_after_best_graph_mapped_rigid_fit_A',round(rms,3))
print('unfitted_RMSD_A',round(float(np.sqrt(np.mean(np.sum((actual_arr-target)**2,axis=1)))),3))
# normalize hydrogens and compare connectivity/stereochemistry derived from the deposited coordinates
Chem.AssignStereochemistryFrom3D(actual)
Chem.RemoveStereochemistry(ideal);Chem.AssignStereochemistryFrom3D(ideal)
a=Chem.RemoveHs(actual);b=Chem.RemoveHs(ideal)
print('actual_3D_structure_smiles',Chem.MolToSmiles(a,True))
print('ideal_structure_smiles',Chem.MolToSmiles(b,True))
print('InChIKeys_equal',inchi.MolToInchiKey(a)==inchi.MolToInchiKey(b),inchi.MolToInchiKey(a))
