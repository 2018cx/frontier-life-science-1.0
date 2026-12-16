from Bio.PDB import MMCIFParser, is_aa, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.spatial.distance import cdist
import numpy as np,json,gzip,csv,xml.etree.ElementTree as ET
from pathlib import Path
D=Path(__file__).parent
p=MMCIFParser(QUIET=True)
ids='3s5y 3tv8 4do5 1r46 3gxn 3s5z 3gxp 3h53 3h54 3h55 3gxt'.split()
s={k:p.get_structure(k,D/f'{k}.cif')[0] for k in ids}
rd={k:MMCIF2Dict(str(D/f'{k}.cif')) for k in ids}
seq={k:str(SeqIO.read(D/f'{k}.fasta','fasta').seq) for k in ['gla','naga']}
A=lambda e: [a for a in e.get_atoms() if a.element not in ('H','D')]
R=lambda c: {r.id[1]:r for r in c if r.id[0]==' ' and r.id[2]==' ' and is_aa(r,standard=True) and 'CA' in r}
xyz=lambda a: np.array([x.coord for x in a])
for k in ids:
 d=rd[k]; q=seq['naga' if k.startswith(('4do','3h5')) else 'gla']; print(k,d.get('_refine.ls_d_res_high'),d.get('_symmetry.space_group_name_H-M'),d.get('_exptl_crystal_grow.pH'),[(c.id,len(R(c)),min(R(c)),max(R(c)),[(i,seq1(r.resname),(q[i-1] if 1<=i<=len(q) else "tag")) for i,r in R(c).items() if i > len(q) or seq1(r.resname)!=q[i-1]]) for c in s[k] if R(c)])
ligid={'3s5y':'DGJ','3tv8':'DGJ','4do5':'DGJ','3gxp':'GLA','3s5z':'GLA','3h55':'GLA','3h54':'A2G','3gxt':'NOJ'}
rows=[]
def ligand(k,c):return next((r for r in s[k][c] if r.resname==ligid[k]),None)
for k,l in ligid.items():
 for c in 'AB':
  if c not in s[k] or (L:=ligand(k,c)) is None: continue
  la=A(L); ba=[a for ch in s[k] for r in R(ch).values() for a in A(r)]; dis=cdist(xyz(ba),xyz(la))
  local={}
  for i,j in zip(*np.where(dis<=4.0)):
   a,b=ba[i],la[j]; r=a.parent; ca=r.parent.id; ri=r.id[1]; res=f'{ca}:{r.resname}{ri}'
   rows.append((k,c,L.id[1],ca,r.resname,ri,a.id,b.id,dis[i,j],int(a.element in 'NO' and b.element in 'NO' and dis[i,j]<=3.5)))
   local[res]=min(local.get(res,100),dis[i,j])
  print('contact',k,c,L.id[1],len(la),' '.join(f'{r}:{v:.2f}' for r,v in local.items())); print('polar candidates',' '.join(f'{r[3]}:{r[4]}{r[5]}:{r[6]}-{r[7]}:{r[8]:.2f}' for r in rows if r[:2]==(k,c) and r[-1]));
  nearwater=[]
  for ch in s[k]:
   for r in ch:
    if r.resname=='HOH':
     v=cdist(xyz(A(r)),xyz(la)).min()
     if v<=3.5: nearwater.append((ch.id,r.id[1],round(v,2)))
  print('near waters',nearwater)
with open(D/'contacts.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('pdb ligand_chain ligand_number residue_chain aa position protein_atom ligand_atom distance polar'.split());w.writerows(rows)
for k in ('3s5y','3tv8','4do5'):
 d=ET.parse(gzip.open(D/f'{k}_val.xml.gz')); print('density',k,[(o.get('chain'),o.get('resnum'),o.get('rscc'),o.get('rsr'),o.get('avgoccu')) for o in d.findall('.//ModelledSubgroup') if o.get('resname')=='DGJ'])
pock=set(r[5] for r in rows if r[0]=='3s5y')
print('GLA union pocket',sorted(pock));

def fit(kr,cr,km,cm,pairs=None):
 r,m=R(s[kr][cr]),R(s[km][cm]); pairs=pairs or [(i,i) for i in sorted(r.keys()&m.keys()) if r[i].resname==m[i].resname];
 def coords(ids):return xyz([r[i]['CA'] for i,j in ids]),xyz([m[j]['CA'] for i,j in ids])
 def super(ids):
  f=Superimposer(); f.set_atoms([r[i]['CA'] for i,j in ids],[m[j]['CA'] for i,j in ids]);return f.rotran
 def disp(ids,t):
  a,b=coords(ids); return np.linalg.norm(b @ t[0]+t[1]-a,axis=1)
 t=super(pairs); d=disp(pairs,t); local=[p for p in pairs if p[0] in pock]; l=disp(local,t); rms=lambda x: np.sqrt(np.mean(x*x)); print('fit',kr,cr,km,cm,'all',len(pairs),round(rms(d),3),'pocket',len(local),round(rms(l),3),'pocket-local',round(rms(disp(local,super(local))),3),'per res',[(i,round(v,2)) for (i,j),v in zip(local,l)],'largest all',sorted([(round(v,2),i) for (i,j),v in zip(pairs,d)],reverse=True)[:5]); return t
for k in ['1r46','3gxn','3s5z','3gxp','3tv8']:
 for c in 'AB':
  t=fit('3s5y',c,k,c)
  ref=ligand('3s5y',c)
  out=[]
  for ch in s[k]:
   for r in ch:
    if r.id[0] not in (' ','W') and len(A(r)):
     v=cdist(xyz(A(r)) @ t[0]+t[1],xyz(A(ref))).min()
     if v<=4.:out.append((ch.id,r.resname,r.id[1],round(v,2)))
  print('nonwater controls near transformed DGJ',k,c,out)
  if k in ('3s5z','3gxp'):
   gal=ligand(k,c); common=sorted(set(a.id for a in A(gal))&set(a.id for a in A(ref))); print('gal common atom distances',[(a,round(np.linalg.norm(gal[a].coord @ t[0]+t[1]-ref[a].coord),2)) for a in common]); print('ring N vs Gal O5',round(np.linalg.norm(gal['O5'].coord @ t[0]+t[1]-ref['N5'].coord),2))
fit('3s5y','A','3s5y','B');fit('1r46','A','1r46','B');fit('3gxn','A','3gxn','B')
a=PairwiseAligner(); a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-0.5
al=a.align(seq['gla'],seq['naga'])[0]; print('paralog alignment',al.counts()); mapped={int(i+1):int(j+1) for i,j in zip(*al.indices) if i>=0 and j>=0}
npock={r[5] for r in rows if r[0]=='4do5'}
print('paralog pocket alignment',[(i,seq['gla'][i-1],mapped.get(i),seq['naga'][mapped[i]-1] if i in mapped else '-', mapped.get(i) in npock) for i in sorted(pock)])
t=fit('3s5y','A','4do5','A',[(i,j) for i,j in mapped.items() if i in R(s['3s5y']['A']) and j in R(s['4do5']['A'])]); l,m=ligand('3s5y','A'),ligand('4do5','A'); print('paralog ligand fit by global CA',[(at.id,round(np.linalg.norm(m[at.id].coord @ t[0]+t[1]-at.coord),2)) for at in A(l)])
# Allele-level map uses nearest DGJ in the same chain for each chain separately.
with open(D/'gla_structure_map.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['position','aa','A_DGJ_A','B_DGJ_A','sasa_A_A2','sasa_B_A2'])
 from Bio.PDB.SASA import ShrakeRupley
 for ch in s['3s5y']:
  for r in list(ch):
   if r.id[0]!=' ': ch.detach_child(r.id)
 ShrakeRupley(n_points=240).compute(s['3s5y'],level='R')
 # Ligand coordinates retained before removing hetero atoms in another model instance.
 ss=p.get_structure('fresh',D/'3s5y.cif')[0]
 for i,aa in enumerate(seq['gla'],1):
  ds=[]; sas=[]
  for c in 'AB':
   rr=R(s['3s5y'][c]).get(i); ll=next(r for r in ss[c] if r.resname=='DGJ')
   ds.append(f'{cdist(xyz(A(rr)),xyz(A(ll))).min():.4f}' if rr else ''); sas.append(f'{rr.sasa:.3f}' if rr else '')
  w.writerow([i,aa,*ds,*sas])
