from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import numpy as np, gzip, json
from collections import defaultdict
from scipy.spatial import cKDTree

path='/app/data/raw/structures/4OGY.pdb.gz'
p=PDBParser(QUIET=True,PERMISSIVE=True)
with gzip.open(path,'rt') as f: s=p.get_structure('4OGY',f)
model=s[0]
# Contact metrics using interface definition <=5A between chains A/B (KLKB1) and H/L/M/N (Fab)
def chain_atoms(ids):
 out=[]
 for cid in ids:
  if cid not in model: continue
  c=model[cid]
  for r in c:
   if r.id[0]!=' ': continue
   for a in r:
    if a.altloc not in (' ','A') or a.element=='H': continue
    out.append((cid,r.id[1],r.resname,a.get_name(),a.get_coord()))
 return out
k=chain_atoms(['A','B']); f=chain_atoms(['H','L','M','N'])
kt=cKDTree(np.array([x[4] for x in k])); ft=cKDTree(np.array([x[4] for x in f]))
cs={}
for cut in [3.5,4.0,4.5,5.0]:
 pairs={(i,j) for i,nb in enumerate(kt.query_ball_tree(ft,cut)) for j in nb}
 # residue pairs and interface residues
 rp=set(); kr=set(); fr=set()
 for i,j in pairs:
  a=k[i];b=f[j]; kr.add((a[0],a[1],a[2]));fr.add((b[0],b[1],b[2]));rp.add(((a[0],a[1]),(b[0],b[1])))
 cs[cut]={'atom_pairs':len(pairs),'residue_pairs':len(rp),'klkb1_res':len(kr),'fab_res':len(fr)}
print('CONTACTS',json.dumps(cs,indent=2))
# salt bridges, H bonds geometric at 3.5 A
ap7={'ASP':['OD1','OD2'],'GLU':['OE1','OE2']}; ap6={'ARG':['NH1','NH2'],'LYS':['NZ'],'HIS':['ND1','NE2']}
# use Bio Builder atom raw directly
atoms={}
for cid in ['A','B','H','L','M','N']:
 for r in model[cid]:
  if r.id[0]==' ':
   for a in r:
    if a.altloc in (' ','A'): atoms[(cid,r.id[1],a.get_name())]=a.coord
sb=[]
for i,nb in enumerate(kt.query_ball_tree(ft,4.0)):
 for j in nb:
  c1,r1,n1,rn1,x1=k[i]; c2,r2,n2,rn2,x2=f[j]
  d=np.linalg.norm(x1-x2)
  if (rn1 in ap7 and n2 in ap7[rn2]) or (rn2 in ap7 and n1 in ap7[rn1]) or (rn1 in ap6 and n2 in ap6[rn2]) or (rn2 in ap6 and n1 in ap6[rn1]):
   if d<=4.0: sb.append((round(float(d),2),c1,r1,rn1,n1,c2,r2,rn2,n2))
# unique residue pair min
sb2={}
for x in sb:
 key=(x[1:4],x[5:8]);
 if key not in sb2 or x[0]<sb2[key][0]: sb2[key]=x
print('\nSALT/IONIC PAIRS',len(sb2))
for x in sorted(sb2.values()):print(x)
# per-residue min distance
mind={}
for i,nb in enumerate(kt.query_ball_tree(ft,6.0)):
 for j in nb:
  d=float(np.linalg.norm(k[i][4]-f[j][4]))
  key=(k[i][0],k[i][1],k[i][2]); mind[key]=min(mind.get(key,99),d)
print('\nKLKB1 interface residues <=5A sorted',len([1 for v in mind.values() if v<=5.0]))
print(sorted([(x[1],x[0],x[2],round(v,2)) for x,v in mind.items() if v<=5.0]))
# catalytic center distances and SASA burial
SASA=ShrakeRupley()
# copy full structure complex vs isolated
complex_model=model.copy()
SASA.compute(complex_model,level='R')
# summarize residue SASA for active site residues and interface
for cid,rn in [('A',434),('A',483),('A',578),('A',479),('A',528),('A',572)]:
 r=complex_model[cid][rn]
 print('SASA complex',cid,rn,r.resname, round(r.sasa,2))
# SASA of KLKB1 residues alone vs complex by calculating isolated chain A/B structure
# Need copy only A/B
from Bio.PDB.Structure import Structure
iso=Structure('iso')
# actually easiest build Model with A/B from model
from Bio.PDB.Model import Model
m=Model(0)
for cid in ['A','B']: m.add(model[cid].copy())
iso.add(m)
SASA.compute(iso,level='R')
for cid,rn in [('A',434),('A',483),('A',578),('A',479),('A',528),('A',572)]:
 r=complex_model[cid][rn]; ri=iso[0][cid][rn]
 print('BURIAL',cid,rn,r.resname,'complex',round(r.sasa,2),'free',round(ri.sasa,2),'delta',round(ri.sasa-r.sasa,2))
# approximate epitope patch span, centroid distance
for label,pts in [('epitope',[k[i][4] for i in range(len(k)) if k[i][0] in ('A','B') and (k[i][0],k[i][1]) in set((x[0],x[1]) for x in mind if mind[x]<=5)]),('active_center',[atoms[('A',434,'NE2')],atoms[('A',483,'OD1')],atoms[('A',578,'OG')]])]:
 pts=np.array(pts); print(label,'n_atoms',len(pts),'centroid',pts.mean(0))
