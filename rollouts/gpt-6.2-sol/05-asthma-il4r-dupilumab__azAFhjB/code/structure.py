from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from Bio import SeqIO
from scipy.spatial.distance import cdist
from scipy.stats import hypergeom
import numpy as np
from pathlib import Path
P=Path('/app/data/raw'); L=Path('/app/analysis/tables')
parser=MMCIFParser(QUIET=True)
ids={'6WGL':('C','AB'),'1IAR':('B','A'),'3BPL':('B','A'),'3BPN':('B','A'),'3BPO':('B','A')}
ref=str(SeqIO.read(P/'P24394.fasta','fasta').seq)
models={i:parser.get_structure(i,P/(i+'.cif'))[0] for i in [*ids,'6WG8']}
for i in models:
 d=MMCIF2Dict(str(P/(i+'.cif'))); print(i,d['_exptl.method'][0],d['_refine.ls_d_res_high'][0],d['_refine.ls_R_factor_R_free'][0]);
sequences=lambda i: [s.replace('\n','') for s in MMCIF2Dict(str(P/(i+'.cif')))['_entity_poly.pdbx_seq_one_letter_code_can']][:2]
print('Free/bound Fab entity sequence identity',[(len(a),len(b),a==b) for a,b in zip(sequences('6WG8'),sequences('6WGL'))])
def protein(i,chs):return [r for ch in chs for r in models[i][ch] if r.id[0]==' ']
def atoms(rs): return [a for r in rs for a in r if a.element not in ('H','D')]
def num(r):return r.id[1]+25
R={i:{num(r):r for r in protein(i,rc)} for i,(rc,pc) in ids.items()}
for i,rr in R.items():
 mismatches=[(n,ref[n-1],seq1(r.resname)) for n,r in rr.items() if ref[n-1]!=seq1(r.resname)];print(i,'mapped',len(rr),min(rr),max(rr),'sequence mismatches',mismatches)
def contact(i,chs):
 a,b=atoms(R[i].values()),atoms(protein(i,chs)); d=cdist([x.coord for x in a],[x.coord for x in b]); mins={}
 for atom,v in zip(a,d.min(axis=1)): n=num(atom.parent); mins[n]=min(mins.get(n,np.inf),v)
 return mins,d
md={i:contact(i,pc)[0] for i,(rc,pc) in ids.items()}; common=set.intersection(*(set(r) for r in R.values()))
with (L/'structural_contacts.tsv').open('w') as f:
 print('UniProt_position','amino_acid',*md,sep='\t',file=f)
 for n in sorted(set.union(*(set(r) for r in R.values()))):print(n,ref[n-1],*(f'{md[i][n]:.3f}' if n in md[i] else 'NA' for i in md),sep='\t',file=f)
for cutoff in (3.5,4,4.5,5):
 ss={i:{n for n,d in ds.items() if d<=cutoff} for i,ds in md.items()}; ab=ss['6WGL']; il4=ss['3BPN']; il13=ss['3BPO']; shared=il4&il13
 print('cutoff',cutoff,'footprint sizes',{i:len(v) for i,v in ss.items()},'Fab agreement IL4 (binary/type I/type II), IL13', [len(ab&ss[i]) for i in list(ss)[1:]],'IL4 replicate overlap',len(il4&ss['1IAR']),len(il4&ss['3BPL']),'shared',len(shared),'Fab within shared',len(shared&ab),sorted(shared&ab))
 if cutoff==4.5:
  print('Fab',sorted(ab),'IL4',sorted(il4),'IL13',sorted(il13));print('coreceptor-C overlapping Fab',[(i,len(ab&{n for n,d in contact(i,'C')[0].items() if d<=cutoff})) for i in ['3BPL','3BPN','3BPO']]);
  for ch in 'AB':
   a,d=contact('6WGL',ch);print('Fab chain',ch,'residue footprint',sum(v<=cutoff for v in a.values()),'atom pairs',int((d<=cutoff).sum()),'minimum distance',float(d.min()))
def area(r,p):
 from Bio.PDB.Model import Model
 from Bio.PDB.Chain import Chain
 s=ShrakeRupley(n_points=480)
 def sums(a,b):
  m=Model(0)
  for c,rs in [('R',a),('P',b)]:
   if not rs: continue
   chain=Chain(c);m.add(chain)
   for j,r in enumerate(rs):
    q=r.copy();q.id=(' ',j+1,' ');chain.add(q)
    for x in list(q):
     if x.element in ('H','D'): q.detach_child(x.id)
  s.compute(m,level='C');return dict((c.id,c.sasa) for c in m)
 joint=sums(r,p); return sums(r,[])['R']-joint['R'],sums([],p)['P']-joint['P']
for i,(rc,pc) in ids.items():print(i,'buried receptor/partner SASA A2',np.round(area(list(R[i].values()),protein(i,pc)),1))
# Fit moving receptor onto the Fab-bound receptor using all common receptor C-alphas.
a=atoms(protein('6WGL','AB'))
for i,(rc,pc) in list(ids.items())[1:]:
 n=sorted(R[i].keys()&R['6WGL'].keys()); xyz=lambda k: np.array([R[k][j]['CA'].coord for j in n],dtype=float); x,y=xyz(i),xyz('6WGL'); X,Y=x-x.mean(0),y-y.mean(0); u,_,vt=np.linalg.svd(X.T@Y); v=np.eye(3);v[-1,-1]=np.linalg.det(u@vt);rot=u@v@vt;shift=y.mean(0)-x.mean(0)@rot
 print(i,'aligned',len(n),'CA RMSD',round(np.sqrt(np.mean(np.sum((x@rot+shift-y)**2,axis=1))),3));
 for ch in pc+('C' if i!='1IAR' else ''):
  b=atoms(protein(i,ch)); d=cdist([e.coord for e in a],np.array([e.coord for e in b])@rot+shift); print(' chain',ch,'pairs <2A',int((d<2).sum()),'clashing Fab/partner residues',len({(a[j].parent.parent.id,a[j].parent.id) for j in np.where((d<2).any(axis=1))[0]}),len({b[j].parent.id for j in np.where((d<2).any(axis=0))[0]}),'min',round(float(d.min()),3))
# Sensitivity: fit only the N-terminal receptor domain sampled by the Fab epitope.
for i,(rc,pc) in list(ids.items())[1:]:
 n=sorted(j for j in (R[i].keys()&R['6WGL'].keys()) if 26<=j<=120); x,y=[np.array([R[k][j]['CA'].coord for j in n],dtype=float) for k in (i,'6WGL')];u,_,vt=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)));rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt;shift=y.mean(0)-x.mean(0)@rot
 b=atoms(protein(i,pc)); d=cdist([e.coord for e in a],np.array([e.coord for e in b])@rot+shift);print('N-site-only fit',i,'n',len(n),'RMSD',round(float(np.sqrt(np.mean(np.sum((x@rot+shift-y)**2,axis=1)))),3),'pairs <2A',int((d<2).sum()))
for n in (75,82):print('Variant site nearest protein partner in each structure (A)',n,ref[n-1],{i:round(md[i][n],2) for i in ids if n in md[i]})
