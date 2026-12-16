from pathlib import Path
import gemmi,pandas as pd,numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule,RDKitMolCreate
root=Path('/app');d=root/'analysis/docking';p=pd.read_csv(root/'analysis/tables/docking.tsv',sep='\t'); refs=['4P6E','6YYO','6YYN']
def ca(i):
 s=gemmi.read_structure(str(d/(i+'.pdb')));return {r.seqid.num:np.array(list(a.pos)) for r in s[0][0].get_polymer() for a in r if a.name=='CA'}
def mol(i,s):return Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(d/(f'{i}_riluzole_{s}.pdbqt')),skip_typing=True))[0])
for i in refs:
 for j in refs[refs.index(i):]:
  l,r=ca(i),ca(j); res=sorted((set(l)&set(r))&set(range(1,218))); A=np.array([l[k] for k in res]); B=np.array([r[k] for k in res]); U,ss,V=np.linalg.svd((B-B.mean(0)).T@(A-A.mean(0))); k=U@np.diag([1,1,np.linalg.det(U@V)])@V; off=A.mean(0)-B.mean(0)@k; print(i,j,'CA alignment RMSD',len(res),np.sqrt(np.mean(np.sum((A-B@k-off)**2,axis=1))))
  for s1,s2 in ([(49213,49213),(98129,98129)] if i!=j else [(49213,98129)]):
   a=mol(i,s1); b=mol(j,s2); conf=b.GetConformer(0); new=conf.GetPositions()@k+off
   for idx,xyz in enumerate(new):conf.SetAtomPosition(idx,xyz)
   print('pose',s1,s2,Chem.rdMolAlign.CalcRMS(b,a,prbId=0,refId=0))
for (i,seed), x in p[p.native_rmsd.notna()].groupby(['receptor','seed']):
 a=x.iloc[0]; b=x.loc[x.native_rmsd.idxmin()]; print('redock',i,seed,'top score and rmsd',a.score,a.native_rmsd,'closest rank and rmsd',b['rank'],b.native_rmsd)
