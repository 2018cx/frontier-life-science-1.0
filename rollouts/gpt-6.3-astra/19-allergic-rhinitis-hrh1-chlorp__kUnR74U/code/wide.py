import numpy as np
from scipy.spatial.distance import cdist
from rdkit import Chem as C
from rdkit.Chem import AllChem as A,Descriptors
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

def coords(p,chain,lig):
 lines=open(p+'.pdb').readlines();r=[l for l in lines if l.startswith('ATOM ') and l[21]==chain];y=[l for l in lines if l.startswith('HETATM') and l[17:20]==lig];xyz=lambda ls:np.array([list(map(float,l[30:54].split())) for l in ls]);R=xyz(r);Y=xyz(y);D=cdist(Y,R);idx=[j for j,l in enumerate(r) if l[17:20]=='ASP' and l[12:16].strip().startswith('OD')];i,j=np.unravel_index(D[:,idx].argmin(),D[:,idx].shape);print(p,len(Y),y[i][12:16],r[idx[j]][12:26],round(D[i,idx[j]],2),'min',D.min().round(2),'contacts',sorted(set(r[k][17:26] for k in np.where(D.min(axis=0)<4)[0])));return R,Y,idx
for p in ['8yn2','9lrb','9lrd','7dfl']:coords(p,'R','HSM')
R,Y,idx=coords('8x63','B','Y5E');m=C.MolFromMolFile('cp.sdf');print(C.MolToSmiles(m),Descriptors.MolWt(m),1000/Descriptors.MolWt(m));m.GetAtomWithIdx(1).SetFormalCharge(1);C.SanitizeMol(m)
# dimethylamino N, linker carbons, pyridyl ring, phenyl ring centroid; Y5E atom indices follow PDB file order
Yref=np.vstack([Y[[18,0,12,14,19,16,3,15,2]],Y[[10,9,8,7,4,5]].mean(0)])
ctrl=C.MolFromMolFile("y.sdf");ctrl.GetAtomWithIdx(18).SetFormalCharge(1);C.SanitizeMol(ctrl)
for stereo in [*EnumerateStereoisomers(m),ctrl]:
 control=stereo is ctrl;ni=18 if control else 1
 s=C.AddHs(stereo);ids=A.EmbedMultipleConfs(s,300,randomSeed=156,numThreads=3);ens=A.MMFFOptimizeMoleculeConfs(s,numThreads=3,maxIters=500);emin=min(e for status,e in ens if not status);scores=[]
 for q,(status,e) in zip(ids,ens):
  if status or e>emin+25:continue
  X=s.GetConformer(q).GetPositions()[:stereo.GetNumAtoms()];Xref=np.vstack([X[[18,0,12,14,19,16,3,15,2]],X[[10,9,8,7,4,5]].mean(0)]) if control else np.vstack([X[[1,5,4,7,2,17,18,15,10]],X[[6,8,9,13,14,16]].mean(0)]);a=Xref-Xref.mean(0);b=Yref-Yref.mean(0);u,_,v=np.linalg.svd(a.T@b);rot=u@np.diag([1,1,np.linalg.det(u@v)])@v;Z=(X-Xref.mean(0))@rot+Yref.mean(0);D=cdist(Z,R);scores.append([np.sqrt(((a@rot-b)**2).sum()/len(a)),D.min(),D[ni,idx].min(),e-emin,q]);
  for k,pt in enumerate(Z):s.GetConformer(q).SetAtomPosition(k,pt)
 print(C.MolToSmiles(stereo),len(scores),'rmsd,minDist,N-Asp,relE,id');print(np.round(sorted(scores)[:2],3));good=[t for t in scores if t[1]>=2.5 and t[2]<=4];print('stricter',sum(t[1]>=2.7 for t in good));print('filtered',len(good),np.round(sorted(good)[:1],3));best=min(good or scores);C.MolToMolFile(C.RemoveHs(s),'wide'+str(stereo.GetAtomWithIdx(3).GetChiralTag())+'.mol',confId=best[-1])
