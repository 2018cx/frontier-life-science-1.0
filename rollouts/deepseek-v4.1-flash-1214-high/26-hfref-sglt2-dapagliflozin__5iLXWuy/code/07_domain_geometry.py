import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
P=MMCIFParser(QUIET=True)
def cas(path):
 st=P.get_structure('x',path)[0]['A'];return {r.id[1]:np.array(r['CA'].coord,float) for r in st if r.id[0]==' ' and 'CA' in r}
def align(A,B):
 pc=A.mean(0);qc=B.mean(0);U,S,Vt=np.linalg.svd((A-pc).T@(B-qc));d=np.linalg.det(Vt.T@U.T);R=Vt.T@np.diag([1,1,d])@U.T
 return R,qc-pc@R.T
def rms(A,B,R,t):return np.sqrt(np.mean(np.sum((A@R.T+t-B)**2,axis=1)))
q=cas('/app/analysis/data/8HEZ.cif')
for rid in ['7YNK','7YNJ']:
 r=cas(f'/app/analysis/data/{rid}.cif')
 print('\ncompare 8HEZ to',rid)
 for name,inds in [('N30-280',range(30,281)),('C300-600',range(300,601)),('all',range(30,601))]:
  ids=[x for x in inds if x in q and x in r];A=np.array([r[x] for x in ids]);B=np.array([q[x] for x in ids]);R,t=align(A,B)
  print(name,'fit n',len(ids),'rmsd',rms(A,B,R,t),'centroid shift of fitted',np.linalg.norm(A.mean(0)@R.T+t-B.mean(0)))
 # fit N, evaluate C, and inverse
 for fitname,fitrng,evalrng in [('fitN',range(30,281),range(300,601)),('fitC',range(300,601),range(30,281))]:
  ids=[x for x in fitrng if x in q and x in r];A=np.array([r[x] for x in ids]);B=np.array([q[x] for x in ids]);R,t=align(A,B)
  ids2=[x for x in evalrng if x in q and x in r];A2=np.array([r[x] for x in ids2]);B2=np.array([q[x] for x in ids2]);print(fitname,'fit rms',rms(A,B,R,t),'eval rms',rms(A2,B2,R,t),'eval centroid shift',np.linalg.norm(A2.mean(0)@R.T+t-B2.mean(0)))
