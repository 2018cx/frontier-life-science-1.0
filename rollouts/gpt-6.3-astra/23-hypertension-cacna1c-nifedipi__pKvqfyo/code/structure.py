import gemmi,numpy as np
from Bio import Align
from scipy.spatial.distance import cdist
from rdkit import Chem
for fn in ['nif.sdf','c5u']:
 m=Chem.SDMolSupplier(fn)[0]; print(fn,Chem.MolToSmiles(m),Chem.MolToInchiKey(m))
def load(name,c):
 st=gemmi.read_structure(name+'.cif');chain=st[0][c];print(name,c,st.resolution);return [r for r in chain.get_polymer() if 'CA' in r],chain
def xyz(rs):return np.array([list(a.pos) for r in rs for a in r if a.element.name!='H'])
def ca(rs):return np.array([list(r['CA'][0].pos) for r in rs])
def seq(rs):return ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in rs)
def name(r):return r.name+str(r.seqid)
a,ch=load('6jp5','A');drug=xyz([r for r in ch if r.name=='C5U']);dist=np.array([cdist(drug,xyz([r])).min() for r in a]);print('atoms',len(drug));print('contacts',[(name(a[i]),round(float(dist[i]),2)) for i in np.where(dist<=4.5)[0]])
al=Align.PairwiseAligner(match_score=2,mismatch_score=-1,open_gap_score=-6,extend_gap_score=-.3)
for id,c in [('8hmb','D'),('8hlp','A')]:
 b,chain=load(id,c);idx=al.align(seq(a),seq(b))[0].indices;ii,jj=idx[:,idx.min(axis=0)>=0];eq=np.array([a[i].name==b[j].name for i,j in zip(ii,jj)]);print('aligned',len(ii),eq.sum());print('pairs',[(name(a[i]),name(b[j])) for i,j in zip(ii,jj) if dist[i]<=4.5]);
 for lim in [4,4.5,5,10]:print(lim,(dist<=lim).sum(),(dist[ii]<=lim).sum(),eq[dist[ii]<=lim].sum())
 mask=dist[ii]<=10;x=ca(a)[ii[mask]];y=ca(b)[jj[mask]];X=x-x.mean(0);Y=y-y.mean(0);u,s,v=np.linalg.svd(X.T@Y);R=u@v;assert np.linalg.det(R)>0;pose=(drug-x.mean(0))@R+y.mean(0);d=cdist(pose,xyz(b));print('rmsd',np.sqrt(np.mean(np.sum((X@R-Y)**2,1))),'min',d.min(),'clashes <2A', (d<2).sum());
 if id=='8hmb':
  ben=xyz([r for r in chain if r.name=='A1AC8']);print('ben overlap <2',sum(cdist(pose,ben).min(1)<2),'of',len(pose));print('shared contacts',sum(cdist(ben,xyz([b[j]])).min()<=4.5 for i,j in zip(ii,jj) if dist[i]<=4.5))
