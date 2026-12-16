#!/usr/bin/env python3
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
import numpy as np, json, copy, numpy.linalg as la
parser=MMCIFParser(QUIET=True)
def load(f): return parser.get_structure('x',f)[0]['A']
def reslist(c): return [r for r in c if r.id[0]==' ']
def align_global(a,b, match=2,mismatch=-1,gap=-5):
 a=[a[i:i+3] for i in range(0,len(a),3)]; b=[b[i:i+3] for i in range(0,len(b),3)]; n,m=len(a),len(b); dp=np.zeros((n+1,m+1),dtype=np.int32); tr=np.zeros((n+1,m+1),dtype=np.int8)
 dp[:,0]=np.arange(n+1)*gap;dp[0,:]=np.arange(m+1)*gap;tr[1:,0]=1;tr[0,1:]=2
 for i in range(1,n+1):
  for j in range(1,m+1):
   z=(dp[i-1,j-1]+(match if a[i-1]==b[j-1] else mismatch),dp[i-1,j]+gap,dp[i,j-1]+gap)
   k=int(np.argmax(z));dp[i,j]=z[k];tr[i,j]=k
 i,j=n,m;map_ab={}
 while i or j:
  k=tr[i,j]
  if k==0:
   map_ab[i-1]=j-1
   i-=1;j-=1
  elif k==1:i-=1
  else:j-=1
 return {int(i):int(j) for i,j in map_ab.items() if int(i)<len(a) and int(j)<len(b)}
c2=load('/app/data/raw/8HEZ.cif');c1=load('/app/data/raw/7SLA.cif');r2=reslist(c2);r1=reslist(c1)
a2=''.join(r.resname for r in r2);a1=''.join(r.resname for r in r1);mp=align_global(a2,a1)
print('SGLT2 residues',len(r2),'SGLT1 residues',len(r1),'identity',sum(a2[3*i:3*i+3]==a1[3*j:3*j+3] for i,j in mp.items()),'aligned',len(mp))
lig=next(r for r in c2 if r.get_resname()=='LE6');pairs=[]
for idx,r in enumerate(r2):
 ap=[(at1-at2,at1.get_name(),at2.get_name()) for at1 in lig for at2 in r if at2.element!='H']
 d,x,y=min(ap,key=lambda q:q[0])
 if d<=5.5:pairs.append((float(d),idx,r,x,y))
pairs.sort(key=lambda q:q[0])
print('Dapagliflozin LE6 contacts <=4.5 A in 8HEZ chain A:')
contacts=[]
for d,idx,r,x,y in pairs:
 mapped=mp.get(idx); equiv=f'{r1[mapped].resname}{r1[mapped].id[1]}' if mapped is not None else 'unmapped'
 print(f'{r.resname}{r.id[1]} ligand:{x} protein:{y} {d:.3f} A -> SGLT1 {equiv}')
 if d<=4.5:contacts.append({'sglt2_res':f'{r.resname}{r.id[1]}','ligand_atom':x,'protein_atom':y,'min_dist_A':round(d,3),'sglt1_equiv':equiv})
sr=ShrakeRupley();solo=copy.deepcopy(c2)
for rr in list(solo.get_residues()):
 if rr.get_resname()!='LE6':solo.detach_child(rr.id)
sr.compute(solo,level='R');sr.compute(c2,level='R');ls=next(r for r in solo.get_residues() if r.get_resname()=='LE6');ll=next(r for r in c2.get_residues() if r.get_resname()=='LE6')
print(f'LE6 SASA isolated {ls.sasa:.1f}; complex {ll.sasa:.1f}; buried {ls.sasa-ll.sasa:.1f}')
X=np.array([at.coord for at in lig]);print('centroid',np.round(X.mean(0),2),'PCA extents',np.round(4*np.sqrt(la.eigvalsh(np.cov(X.T))),2))
print('mp ranges',min(mp),max(mp),min(mp.values()),max(mp.values()),len(r2),len(r1));
keys=sorted(mp)
Xca=np.array([r2[i]['CA'].coord for i in keys]);Yca=np.array([r1[mp[i]]['CA'].coord for i in keys]);cx=Xca.mean(0);cy=Yca.mean(0);H=(Xca-cx).T@(Yca-cy);U,S,Vt=la.svd(H);R=Vt.T@U.T
if la.det(R)<0:Vt[-1]*=-1;R=Vt.T@U.T
errs=np.sqrt((((Xca-cx)@R.T+cy-Yca)**2).sum(1));print(f'CA global n={len(Xca)} RMSD={np.sqrt((errs**2).mean()):.3f} max={errs.max():.3f}')
pid={idx for d,idx,r,x,y in pairs if d<=4.5};pk=[i for i in pid if i in mp];Xp=np.array([r2[i]['CA'].coord for i in pk]);Yp=np.array([r1[mp[i]]['CA'].coord for i in pk]);Yp_aligned=(Xp-cx)@R.T+cy
print(f'pocket CA after global alignment RMSD={np.sqrt((((Yp_aligned-Yp)**2).sum(1)).mean()):.3f} n={len(Xp)}')

print('contacts: polar/charged',sum(1 for d,i,r,x,y in pairs if d<=4.5 and r.resname in 'SER THR ASN GLN HIS GLU LYS ASP ARG'.split()),'nonpolar',sum(1 for d,i,r,x,y in pairs if d<=4.5 and r.resname in 'ALA VAL LEU ILE PHE TRP TYR GLY CYS MET PRO'.split()))
json.dump({'contacts':contacts,'sasa_isolated':float(ls.sasa),'sasa_complex':float(ll.sasa),'buried_sasa':float(ls.sasa-ll.sasa),'global_ca_rmsd':float(np.sqrt((errs**2).mean())),'common_ca_n':len(Xca),'pocket_ca_aligned_rmsd':float(np.sqrt((((Yp_aligned-Yp)**2).sum(1)).mean()))},open('/app/analysis/tables/structural_analysis.json','w'),indent=2)
