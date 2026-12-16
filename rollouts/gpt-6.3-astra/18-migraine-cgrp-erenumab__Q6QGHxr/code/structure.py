from Bio.PDB import PDBParser,Superimposer
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree
import numpy as np,csv,json
v=next(a[6:8] for a in csv.reader(open('seq.csv')) if a[0]=='Erenumab')
def load(s):return PDBParser(QUIET=True).get_structure(s,s+'.pdb')[0]
a,b=map(load,['6UMG','6E3Y'])
def atoms(m,ids):return [x for c in ids for r in m[c] if r.id[0]==' ' for x in r if x.element!='H']
def xyz(t):return np.array([x.coord for x in t])
def num(x):return x.parent.id[1]
def footprint(t,u):return set(num(x) for x,d in zip(t,cKDTree(xyz(u)).query(xyz(t))[0]) if d<=4.5)
p=atoms(b,'P')
for ids in ['HLCR','hlcr']:
 for c,s in zip(ids,v):
  q=''.join(seq1(r.resname) for r in a[c] if r.id[0]==' ');print(c,len(s),q.startswith(s),q[:10])
 fab=atoms(a,ids[:2]);pairs=[]
 for c,k in zip(ids[2:],'RE'):
  t=atoms(a,c);u=atoms(b,k);f=footprint(t,fab);g=footprint(u,p);print(c,len(f),sorted(f),'CGRP',sorted(g),'shared',sorted(f&g))
  pairs.append([(r['CA'],b[k][r.id]['CA']) for r in a[c] if r.id[0]==' ' and r.id in b[k] and 'CA' in r and 'CA' in b[k][r.id] and r.resname==b[k][r.id].resname])
 for z in [sum(pairs,[]),*pairs]:
  sup=Superimposer();sup.set_atoms(*zip(*z));rot,tr=sup.rotran;d=cKDTree(xyz(fab)).query(xyz(p)@rot+tr)[0];print(len(z),round(sup.rms,3),sum(d<2),sorted(set(num(x) for x,y in zip(p,d) if y<2)))
 print('opposite copy contacts',len(footprint(atoms(a,ids[2:].swapcase()),fab)))
o=json.load(open('trial'))['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
for m in o[:2]:
 y=np.array([float(r['value']) for r in m['classes'][0]['categories'][0]['measurements']]);print(y,y[1:]-y[0]);
 if y[0]>0:
  n=np.array([int(x['value']) for x in m['denoms'][0]['counts']]);q=y/100;var=q*(1-q)/n;print('RD CI',(q[1:]-q[0])[:,None]+np.sqrt(var[1:]+var[0])[:,None]*[-1.96,1.96])
