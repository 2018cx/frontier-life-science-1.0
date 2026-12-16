from rdkit import Chem
import numpy as np,json,re
ref=Chem.SDMolSupplier('/app/analysis/data/baricitinib_3d.sdf',removeHs=False)[0];ref=Chem.RemoveHs(ref)
for b in ref.GetBonds(): b.SetBondType(Chem.BondType.SINGLE)
def remark_map(pdbqt):
 lines=open(pdbqt).read().splitlines();smi=next(l.split('REMARK SMILES ',1)[1] for l in lines if l.startswith('REMARK SMILES ') and not l.startswith('REMARK SMILES IDX'))
 pairs=[]
 for l in lines:
  if l.startswith('REMARK SMILES IDX '):
   nums=list(map(int,l.split()[3:]));pairs += [(nums[i],nums[i+1]) for i in range(0,len(nums),2)]
 return smi,dict(pairs)
def pose(pdbqt):
 smi,idx=remark_map(pdbqt);m=Chem.MolFromSmiles(smi)
 # normalized query for bond order-independent isomorphism
 for b in m.GetBonds():b.SetBondType(Chem.BondType.SINGLE)
 pos={}
 go=True
 for l in open(pdbqt):
  if l.startswith('MODEL'):go=True
  elif l.startswith('ENDMDL'):break
  elif l.startswith(('ATOM','HETATM')) and go and not l[12:16].strip().startswith('H'):
   pos[int(l[6:11])]=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
 # map smiles atom index (1-based) to reference index
 matches=ref.GetSubstructMatches(m,uniquify=False,useChirality=False,maxMatches=10000)
 out=[]
 for mt in matches:
  arr=np.zeros((ref.GetNumAtoms(),3))
  for si,m1 in enumerate(mt):arr[m1]=pos[idx[si+1]]
  out.append(arr)
 return out,m,len(matches)
def expmol(pdb,resn,rn):
 block=[l for l in open(pdb) if l.startswith(('ATOM','HETATM')) and l[17:20].strip()==resn and int(l[22:26])==rn]
 em=Chem.MolFromPDBBlock(''.join(block),sanitize=False,removeHs=True,proximityBonding=True)
 for b in em.GetBonds():b.SetBondType(Chem.BondType.SINGLE)
 return em
res={}
for name,pdb,resn,rn in [('6WTO','/app/analysis/data/6WTO.pdb','3JW',1203),('4W9X','/app/analysis/data/4W9X.pdb','3JW',403)]:
 em=expmol(pdb,resn,rn);poses,nm,_=pose(f'/app/analysis/results/vina_{name}.pdbqt')
 # map query smiles atoms to experimental via ref->exp matches
 expmatches=em.GetSubstructMatches(ref,uniquify=False,useChirality=False,maxMatches=10000)
 vals=[]
 for p in poses:
  for mt in expmatches:
   e=np.array([list(em.GetConformer().GetAtomPosition(j)) for j in mt])
   vals.append(float(np.sqrt(np.mean(np.sum((p-e)**2,axis=1)))))
 res[name]={'best_symmetry_rmsd_A':min(vals),'pose_mappings':len(poses),'exp_mappings':len(expmatches),'n_evaluations':len(vals)}
# sanity: initial ligand vs PubChem coordinate graph only (not orientation mapped here)
print(json.dumps(res,indent=2));open('/app/analysis/results/dock_redocking_rmsd.json','w').write(json.dumps(res,indent=2))
