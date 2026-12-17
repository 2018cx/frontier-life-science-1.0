from Bio import SeqIO,Align
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as desc
from rdkit.Chem.MolStandardize import rdMolStandardize as std
import numpy as np, pandas as pd, gzip,xml.etree.ElementTree as ET
from pathlib import Path
raw=Path('raw'); canon=std.TautomerEnumerator()
def chemical(n):
 m=Chem.MolFromMolFile(str(raw/(n+'.sdf'))); m=canon.Canonicalize(std.Uncharger().uncharge(m));return desc.CalcMolFormula(m),Chem.MolToSmiles(m),Chem.MolToInchiKey(m)[:14],sum(b.GetBeginAtom().GetSymbol()==b.GetEndAtom().GetSymbol()=='N' for b in m.GetBonds())
for n in ['allopurinol','oxypurinol','141','hypoxanthine','HPA','xanthine','XAN','uric%20acid','URC','febuxostat','TEI']:print(n,*chemical(n))
h,b=[str(SeqIO.read(raw/(k+'.fasta'),'fasta').seq) for k in ['P47989','P80457']];al=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-10,extend_gap_score=-.5).align(b,h)[0]; mp={i+1:j+1 for i,j in zip(*al.indices) if min(i,j)>=0};print('bov-human',len(b),len(h),len(mp),sum(b[i-1]==h[j-1] for i,j in mp.items()),'identity on paired',sum(b[i-1]==h[j-1] for i,j in mp.items())/len(mp))
def load(k):
 m=MMCIF2Dict(str(raw/(k+'.cif')));print(k,'resolution',m['_refine.ls_d_res_high'][0],'accession',m['_struct_ref.pdbx_db_accession']);d=pd.DataFrame({x:m['_atom_site.'+x] for x in 'group_PDB type_symbol auth_asym_id auth_atom_id auth_comp_id auth_seq_id label_alt_id occupancy Cartn_x Cartn_y Cartn_z'.split()});d.columns='gp el chain atom res pos alt occ x y z'.split();d=d.astype({'pos':int,'occ':float,'x':float,'y':float,'z':float});return d[~d.el.isin(['H','D'])]
def xyz(d):return d[['x','y','z']].to_numpy()
def ca(d):return d[(d.gp=='ATOM')&(d.atom=='CA')].drop_duplicates('pos').set_index('pos')
def fit(X,Y):
 a=X.mean(0);b=Y.mean(0);U,S,V=np.linalg.svd((X-a).T@(Y-b));R=U@np.diag([1,1,np.sign(np.linalg.det(U@V))])@V
 f=lambda T:(T-a)@R+b;return f, np.sqrt(np.mean(np.sum((f(X)-Y)**2,1)))
rows=[]
for k,lig in [('3BDJ','141'),('3EUB','XAN'),('3NRZ','HPA'),('3AMZ','URC'),('1N5X','TEI'),('8J79','141'),('7D6O','141')]:
 d=load(k);p=raw/(k.lower()+'.xml.gz');scores={}
 if p.exists():
  for node in ET.parse(gzip.open(p)).iter('ModelledSubgroup'):
   if node.get('resname')==lig:scores[node.get('chain')]=node.get('rscc')
 for (ch,alt),l in d[d.res==lig].groupby(['chain','alt'],sort=False):
  z=d[d.chain==ch];prot=z[z.gp=='ATOM'];mo=xyz(z[z.el=='MO']);L=xyz(l);near=cdist(L,mo).min(1);P=ca(z);dist=cdist(L,xyz(prot)).min(0);cs=sorted(set(prot.pos[dist<=4]));
  if k=='3BDJ' and ch=='A':
   ref=L;C=P;ns=C.index[cdist(xyz(C),L).min(1)<12];contact=cs
   print('contact map',[(b[i-1]+str(i),h[mp[i]-1]+str(mp[i])) for i in cs]); print('other cofactor nearest ligand distance',[(r,cdist(L,xyz(z[z.res==r])).min()) for r in ['FAD','FES']]);print('I1179 mapped bovine',[(i,b[i-1],cdist(L,xyz(prot[prot.pos==i])).min()) for i,j in mp.items() if j==1179]);
  common=ns.intersection(P.index);assert all(C.loc[i,'res']==P.loc[i,'res'] for i in common);f,rms=fit(xyz(P.loc[common]),xyz(C.loc[common]));cross=cdist(f(L),ref)
  rows.append([k,lig,ch,alt,l.occ.mean(),scores.get(ch),l.iloc[near.argmin()].atom,near.min(),len(common),rms,np.linalg.norm(f(L).mean(0)-ref.mean(0)),sum(cross.min(1)<1.5),len(l),len(set(cs)&set(contact))])
out=pd.DataFrame(rows,columns='pdb lig chain alt occ RSCC atom dMo nCA rmsd deltaCentroid overlap1.5 size commonResidues'.split());print(out.round(3).to_string(index=False));out.to_csv('tables/pocket.tsv',sep='\t',index=False)
D=load('2CKJ');print('human Mo count',len(D[D.el=='MO']));
for c in ['A','B']:
 H=ca(D[D.chain==c]);print('human',c,'aligned contacts',[(i,mp[i],H.loc[mp[i],'res']) for i in contact if mp[i] in H.index]);r=[i for i in ns if mp[i] in H.index];m=[mp[i] for i in r];print('human pocket seq check',sum(seq1(H.loc[j,'res'])==h[j-1] for j in m),len(m),'rms',fit(xyz(H.loc[m]),xyz(C.loc[r]))[1]);
