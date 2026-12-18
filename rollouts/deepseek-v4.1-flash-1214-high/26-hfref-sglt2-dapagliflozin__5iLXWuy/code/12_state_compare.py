import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio import SeqIO,Align
P=MMCIFParser(QUIET=True)
files={'8HEZ':'P31639','7VSI':'P31639','7YNK':'P31639','7YNJ':'P31639','7WMV':'P13866'}
def cas(path):
 st=P.get_structure('x',path)[0]['A'];return {r.id[1]:np.array(r['CA'].coord,float) for r in st if r.id[0]==' ' and 'CA' in r}
seq={a:str(next(SeqIO.parse(f'/app/analysis/data/{a}.fasta','fasta')).seq) for a in ['P31639','P13866']}
al=Align.PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-10;al.extend_gap_score=-0.5
a=al.align(seq['P31639'],seq['P13866'])[0];maps={('P31639','P13866'):{},('P13866','P31639'):{}}
for (as_,ae),(bs,be) in zip(a.aligned[0],a.aligned[1]):
 for x,y in zip(range(as_,ae),range(bs,be)):
  maps[('P31639','P13866')][x+1]=y+1;maps[('P13866','P31639')][y+1]=x+1
cs={k:cas('/app/analysis/data/'+k+'.cif') for k in files}
def align(A,B):
 pc=A.mean(0);qc=B.mean(0);U,S,Vt=np.linalg.svd((A-pc).T@(B-qc));d=np.linalg.det(Vt.T@U.T);R=Vt.T@np.diag([1,1,d])@U.T;t=qc-pc@R.T;return R,t
def rms(A,B,R,t):return float(np.sqrt(np.mean(np.sum((A@R.T+t-B)**2,axis=1))))
def commoncoords(a,b,ids):
 src=files[a];dst=files[b];outa=[];outb=[];mp=maps.get((dst,src),{})
 for i in ids:
  j=i if src==dst else mp.get(i)
  if i in cs[b] and j in cs[a]:outa.append(cs[a][j]);outb.append(cs[b][i])
 return np.array(outa),np.array(outb)
# N/C domain ranges (SGLT2 numbering); align C and evaluate N to measure relative interdomain orientation
for x in files:
 print(x,'chainA CA',len(cs[x]))
print('\nC-domain-fit N-domain RMSD (SGLT2-numbering C 300-600, N 30-280)')
for a in files:
 vals=[]
 for b in files:
  Ac,Bc=commoncoords(a,b,range(300,601));An,Bn=commoncoords(a,b,range(30,281));R,t=align(Bc,Ac);vals.append(rms(Bn,An,R,t))
 print(a,' '.join(f'{v:.2f}' for v in vals))
# full CA rms using aligned mapping and same protein direct for SGLT2
print('\nFull structural RMSD')
for a in files:
 vals=[]
 for b in files:
  A,B=commoncoords(a,b,range(30,601));R,t=align(B,A);vals.append(rms(A,B,R,t))
 print(a,' '.join(f'{v:.2f}' for v in vals))
