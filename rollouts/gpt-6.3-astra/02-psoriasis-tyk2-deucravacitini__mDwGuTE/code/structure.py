import numpy as np,gemmi as gm,shlex
from scipy.spatial.distance import cdist
from Bio import Align
from Bio.Align import substitution_matrices
from rdkit import Chem
m=Chem.MolFromMolFile('drug',removeHs=False);print(Chem.MolToInchiKey(m),Chem.MolToSmiles(Chem.RemoveHs(m)));print('D',[(a.GetIdx(),a.GetNeighbors()[0].GetIdx()) for a in m.GetAtoms() if a.GetIsotope()==2]);
for a in m.GetAtoms():a.SetIsotope(0)
lb=Chem.MolFromSmiles(next(shlex.split(l)[-1] for l in open('lb') if 'SMILES_CANONICAL' in l));print(Chem.MolToInchiKey(Chem.RemoveHs(m)),Chem.MolToInchiKey(lb),Chem.MolToSmiles(Chem.RemoveHs(m))==Chem.MolToSmiles(lb))
def chain(file,c='A'):
 s=gm.read_pdb(file);s.merge_chain_parts();s.remove_hydrogens();return s[0][c]
def protein(c):return {r.seqid.num:r for r in c if r.het_flag=='A' and r.find_atom('CA','*')}
def xyz(a):return np.array(a.pos.tolist())
def ca(r):return xyz(r.find_atom('CA','*'))
def aa(r):return gm.find_tabulated_residue(r.name).one_letter_code
def name(r):return aa(r)+str(r.seqid.num)
seq=[''.join(open(k).read().splitlines()[1:]) for k in ['un','j1','j2','j3']];align=Align.PairwiseAligner(substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5);maps=[{i+1:j+1 for i,j in zip(*align.align(seq[0],s)[0].indices) if min(i,j)>=0} for s in seq];rad={'C':1.7,'O':1.52,'N':1.55,'S':1.8}
for ch in 'AB':
 c=chain('p',ch);p=protein(c);lig=next(r for r in c if r.name=='LB7');L=np.array(list(map(xyz,lig)));print(ch,len(p),sum(aa(r)==seq[0][i-1] for i,r in p.items() if i>=575));dist={i:cdist([xyz(a) for a in r],L).min() for i,r in p.items()};pocket=[i for i in p if dist[i]<=4];print('contacts',' '.join(name(p[i]) for i in pocket));print('polar',[(name(r),a.name,b.name,round(a.pos.dist(b.pos),2)) for r in p.values() for a in r for b in lig if a.element.name in 'NO' and b.element.name in 'NO' and a.pos.dist(b.pos)<3.3]);print('I684',dist[684]);
 if ch=='A':
  for mp,s in zip(maps,seq):print(' '.join(s[mp[i]-1]+str(mp[i]) if i in mp else '-' for i in pocket))
 for file,j,cc in [('p',0,'B'),('apo',0,'A'),('jak1',1,'A'),('jak1',1,'B'),('a2',2,'A')]+[('af'+str(i),i,'A') for i in range(4)]:
  q=protein(chain(file,cc));mp=maps[j];out=[]
  for cutoff in [8,10,12]:
   ix=[i for i in p if dist[i]<=cutoff and mp.get(i) in q];X=np.array([ca(q[mp[i]]) for i in ix]);Y=np.array([ca(p[i]) for i in ix]);x=X.mean(0);y=Y.mean(0);u,_,v=np.linalg.svd((X-x).T@(Y-y));R=u@v;assert np.linalg.det(R)>0;fit=lambda a:(xyz(a)-x)@R+y;atoms=[(r,a) for r in q.values() for a in r if a.element.name in rad];D=cdist([fit(a) for r,a in atoms],L);ov=np.array([rad[a.element.name] for r,a in atoms])[:,None]+np.array([rad[a.element.name] for a in lig])-D;out.append(sum(ov.max(0)>0.8));
   if cutoff==10:
    t=ov.argmax();a,b=np.unravel_index(t,D.shape);r,at=atoms[a];detail=(len(ix),round(np.mean(np.sum(((X-x)@R+y-Y)**2,axis=1))**.5,2),name(r),at.name,lig[b].name,round(D[a,b],2),sorted(set(name(atoms[k][0]) for k in np.where(ov>.8)[0])))
  print(file,cc,out,detail)
for file in ['kin','apo']:
 c=chain(file);q=protein(c)
 for i in [928,1104]:
  r=q[i];print(file,name(r),'contacts',[(name(o),round(z,2)) for j,o in q.items() if abs(i-j)>1 and (z:=cdist([xyz(a) for a in r if a.name not in ['CA','C','O','N']],[xyz(a) for a in o]).min())<4.5]);print('ligands',[(o.name,o.seqid.num,round(cdist(list(map(xyz,r)),list(map(xyz,o))).min(),2)) for o in c if o.name in ['2TT','MI1']])
