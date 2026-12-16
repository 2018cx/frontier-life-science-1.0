from get import *
from rdkit import Chem as C
from rdkit.Chem import rdMolDescriptors as rd,AllChem as A
import glob,gemmi,numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
ba,coa,w=[C.MolFromMolFile(i+'.sdf') for i in ['ba','coa','W1K']];rx=A.ReactionFromSmarts('[C:1](=[O:2])[OH].[SH:3]>>[C:1](=[O:2])[S:3]');prod=rx.RunReactants((ba,coa))[0][0];C.SanitizeMol(prod)
for m in [ba,coa,prod,w]:print(rd.CalcMolFormula(m),m.GetNumHeavyAtoms(),C.MolToSmiles(m),m.HasSubstructMatch(coa))
open('product.smi','w').write(C.MolToSmiles(prod)+'\n');pool={}
for f in glob.glob('*.cif'):
 b=gemmi.cif.read(f).sole_block();ids=set(b.find_values('_pdbx_entity_nonpoly.comp_id'))
 for k,v in b.find('_chem_comp.',['id','formula']):
  if k in ids:pool[k]=v
print(len(glob.glob('*.cif')),pool)
def xyz(a):return np.array(list(a.pos))
def load(code,lig):
 s=gemmi.read_structure(code+'.cif')[0];p=[(c.name+':'+r.name+str(r.seqid.num),a) for c in s for r in c if r.het_flag=='A' for a in r if not a.is_hydrogen()];ca={i.split(':')[1]:xyz(a) for i,a in p if i.startswith('A:') and a.name=='CA'};l=[r for c in s for r in c if r.name==lig];return ca,p,l
ca,p,ll=load('9R90','W1K');X=np.array([xyz(a) for a in ll[0]]);print('W1K',len(X),[a.name for a in ll[0]])
def contacts(p,x):
 d=cKDTree(x).query([xyz(a) for i,a in p])[0];return sorted(set(i for (i,a),v in zip(p,d) if v<=4))
print('contacts',contacts(p,X));near=[i for i in ca if cKDTree(X).query(ca[i])[0]<12];print('near',len(near))
for code,lig in [('6UUW','COA'),('6HXH','COA'),('6UI9','ACO')]:
 cb,pb,ls=load(code,lig);keys=[i for i in near if i in cb];a,b=[np.array([c[i] for i in keys]) for c in [ca,cb]];r,err=Rotation.align_vectors(a-a.mean(0),b-b.mean(0));trans=lambda y:r.apply(y-b.mean(0))+a.mean(0);l=min(ls,key=lambda l:cKDTree(trans(np.array([xyz(j) for j in l]))).query(X)[0].mean());Y=trans(np.array([xyz(j) for j in l]));ds=cKDTree(Y).query(X)[0];print(code,len(keys),err/np.sqrt(len(keys)),np.median(ds),sum(ds<2),contacts(pb,[xyz(j) for j in l]));print([(j.name,round(j.pos.dist(next(k for k in l if k.element.name=='S').pos),2)) for j in l if j.pos.dist(next(k for k in l if k.element.name=='S').pos)<3])
# align terminal thioester to the deposited acetyl-CoA in 6UI9
prot=cKDTree([xyz(j) for i,j in pb]);co=cKDTree([xyz(j) for j in l if j.name not in ['C','O','CH3','S1P','C2P','C3P']]);print('native methyl nearest protein',prot.query(xyz(l['CH3'][0]))[0]);
for smi in ['CC(=O)SCC','CCCCCCCCCCCCCCCC(=O)SCC',C.MolToSmiles(ba).replace('C(=O)O','C(=O)SCC',1)]:
 mol=C.AddHs(C.MolFromSmiles(smi));par=A.ETKDGv3();par.randomSeed=478;par.numThreads=4;ids=A.EmbedMultipleConfs(mol,200,par);A.MMFFOptimizeMoleculeConfs(mol,numThreads=4);mol=C.RemoveHs(mol);match=mol.GetSubstructMatch(C.MolFromSmarts('CC(=O)SC'));target=np.array([xyz(l[j][0]) for j in ['CH3','C','O','S1P','C2P']]);res=[]
 for conf in mol.GetConformers():
  pts=conf.GetPositions();sub=pts[list(match)];rot,rms=Rotation.align_vectors(target-target.mean(0),sub-sub.mean(0));fit=rot.apply(pts-sub.mean(0))+target.mean(0);tail=fit[[i for i in range(len(pts)) if i==match[0] or C.GetDistanceMatrix(mol)[i,match[0]]<C.GetDistanceMatrix(mol)[i,match[1]]]];res.append([rms/np.sqrt(len(match)),min(prot.query(tail)[0].min(),co.query(tail)[0].min())])
 z=np.array(res);z=z[z[:,0]<.5];print(smi,len(ids),len(z),'pass 2.0,2.5 and max min dist',sum(z[:,1]>=2),sum(z[:,1]>=2.5),z[:,1].max())
