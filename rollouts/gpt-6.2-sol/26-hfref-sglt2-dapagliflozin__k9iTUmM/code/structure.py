from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import Align
from Bio.Align import substitution_matrices
from rdkit import Chem
p=Path('/app/data/raw'); out=Path('/app/analysis/tables')
parse=MMCIFParser(QUIET=True)
ids='8HEZ 7VSI 7YNJ 7YNK 9KKQ 9KMN 8HIN 7WMV 7YNI'.split()
chains={id:parse.get_structure(id,str(p/(id+'.cif')))[0]['A'] for id in ids}
R={id:{r.id[1]:r for r in c if r.id[0]==' ' and 'CA' in r} for id,c in chains.items()}
A=chains['8HEZ']; lig=next(r for r in A if r.resname=='LE6'); la=list(lig); L=np.array([a.coord for a in la]);
for k in ('LE6.sdf','pcsdf'):
 m=Chem.SDMolSupplier(str(p/k))[0]; print(k,Chem.MolToSmiles(m),Chem.MolToInchiKey(m));
print('ligand atoms',','.join(a.name for a in la))

def seqdata(name):return json.loads((p/name).read_text())
s2=seqdata('slc2ali'); s1=seqdata('slc1ali'); seq2=s2['sequence']['value'];seq1=s1['sequence']['value']
aligner=Align.PairwiseAligner();aligner.substitution_matrix=substitution_matrices.load('BLOSUM62');aligner.open_gap_score=-10;aligner.extend_gap_score=-0.5
ali=aligner.align(seq2,seq1)[0]; M={i+1:j+1 for i,j in zip(*ali.indices) if min(i,j)>=0}; print('alignment',len(M),'identical',sum(seq2[i-1]==seq1[j-1] for i,j in M.items()))
ccd=Chem.SDMolSupplier(str(p/'LE6.sdf'),removeHs=False)[0]; cif=MMCIF2Dict(str(p/'8HEZ.cif'))
from Bio.SeqUtils import seq1 as oneletter
print('native number check',[(n,r.resname,seq2[n-1]) for n,r in R['8HEZ'].items() if 1<=n<=len(seq2) and oneletter(r.resname)!=seq2[n-1]])
H={i: f['description'].split('=')[-1] for f in s2['features'] if f['type']=='Transmembrane' for i in range(f['location']['start']['value'],f['location']['end']['value']+1)}
rows=[]; nmap={};
for r in A:
 if r.id[0]!=' ':continue
 j=r.id[1]; atoms=[a for a in r if a.element!='H']; ds=cdist([a.coord for a in atoms],L); i,h=np.unravel_index(np.argmin(ds),ds.shape);
 if ds[i,h]<=4.0:
  rows.append((j,oneletter(r.resname),H.get(j,'loop'),M.get(j),seq1[M[j]-1] if j in M else '-',atoms[i].name,la[h].name,ds[i,h],';'.join(f'{atoms[a].name}:{la[b].name}:{ds[a,b]:.2f}' for a,b in zip(*np.where(ds<=3.5)) if atoms[a].element in 'NO' and la[b].element=='O')))
print('contacts',len(rows));
with (out/'contacts.tsv').open('w') as f:
 print('SGLT2\tAA\ttopology\tSGLT1\tAA\tprotein_atom\tdrug_atom\tdistance_A\tpolar_NO_pairs_up_to_3.5A',file=f)
 for r in rows: print(*r[:7],f'{r[7]:.2f}',r[8],sep='\t',file=f)
for r in R['8HEZ'].values():
 if r.id[1] in (84,98,286,289,290,291,294,453,454,457,460): print(r.id[1],r.resname)
print('ligands',[(id,[(r.resname,r.id[1],len(r)) for r in c if r.id[0]!=' ']) for id,c in chains.items()]);
# Fit transmembrane C-alpha positions, preserving same positions or orthologous columns.
I=[i for i,t in H.items() if t not in ('TM0','TM13')]
def align(id):
 mp=M if id in ('7WMV','7YNI') else {i:i for i in R['8HEZ']}; ii=[i for i in I if i in R['8HEZ'] and mp.get(i) in R[id]]
 X=np.array([R[id][mp[i]]['CA'].coord for i in ii]);Y=np.array([R['8HEZ'][i]['CA'].coord for i in ii]);x=X.mean(0); y=Y.mean(0); u,d,v=np.linalg.svd((X-x).T@(Y-y)); b=np.eye(3);b[-1,-1]=np.linalg.det(u@v);rot=u@b@v
 tr=lambda c:(np.array(c)-x)@rot+y
 return tr,np.sqrt(np.mean(np.sum((Y-tr(X))**2,axis=1))),len(ii)
for id in ids:
 tr,rms,n=align(id);print('TM fit',id,n,round(rms,2));
 for ra,rb in [(98,453),(84,453),(289,398)]:
  mp=M if id in ('7WMV','7YNI') else {i:i for i in R[id]}; a,b=R[id].get(mp.get(ra)),R[id].get(mp.get(rb));
  if a and b:
   aa=[x.coord for x in a if x.name not in ('N','CA','C','O')]; bb=[x.coord for x in b if x.name not in ('N','CA','C','O')];
   if aa and bb: print(' gate probe',ra,rb,'ca,sidechain_min',round(float(a['CA']-b['CA']),2),round(cdist(aa,bb).min(),2));
# Drug glucose ring and substituents assigned from the CCD bond graph, cutting C16--C1.
gly={'C16','C17','C18','C19','C20','C21','O2','O3','O4','O5','O6'}; glyc=L[[a.name in gly for a in la]]; ag=L[[a.name not in gly for a in la]]
ca=lambda n:R['8HEZ'][n]['CA'].coord
# Average signed transmembrane vectors of the resolved helices, using extracellular glycosylation site to orient sign.
vectors=[]
for h in sorted(set(H.values())):
 ii=[i for i in H if H[i]==h and i in R['8HEZ']];
 if len(ii)<15:continue
 v=np.mean([ca(i) for i in ii[-4:]],0)-np.mean([ca(i) for i in ii[:4]],0);v/=np.linalg.norm(v);vectors.append(v*np.sign(v@(ca(250)-glyc.mean(0))))
N=np.mean(vectors,0);N/=np.linalg.norm(N); print('helix-derived outward axis',N,'centroid outward advance aglycone vs glycoside', (ag.mean(0)-glyc.mean(0))@N)
for id,res in [('7YNJ','GYP'),('9KKQ','A1EFW'),('9KMN','A1EFW'),('7YNI','KQC')]:
 tr,_,_=align(id); x=tr([a.coord for a in next(r for r in chains[id] if r.resname==res)]); d=cdist(x,glyc); print('sugar overlay',id,'centroid offset',np.linalg.norm(glyc.mean(0)-x.mean(0)),'nearest mean',d.min(axis=1).mean(),'atoms within 1.5 A',sum(d.min(axis=1)<=1.5),len(x))
na=next(r for r in A if r.resname=='NA'); na_xyz=next(iter(na)).coord
ns=sorted((float(np.linalg.norm(a.coord-na_xyz)),a.get_parent().id[1],a.get_parent().resname,a.name) for a in A.get_atoms() if a.get_parent()!=na and a.element=='O');print('Na nearest oxygens',ns[:9],'Na-ligand nearest',np.linalg.norm(L-na_xyz,axis=1).min())
print('ligand-region contacts nearby hydrophobic substitutions: nearest SGLT2/SGLT1 atom in structural alignment')
tr,_,_=align('7WMV');
for n in R['8HEZ']:
 if n not in M or M[n] not in R['7WMV'] or seq2[n-1]==seq1[M[n]-1]:continue
 q=R['8HEZ'][n]; q1=R['7WMV'][M[n]]
 xyz=[a.coord for a in q if a.name not in ('N','CA','C','O')]; pts=[a.coord for a in q1 if a.name not in ('N','CA','C','O')];
 if not xyz or not pts:continue
 d=cdist(xyz,L).min(); d1=cdist(tr(pts),L).min();
 if min(d,d1)<6:print(f'{q.resname}{n} -> {q1.resname}{M[n]} SGLT2={d:.2f} SGLT1={d1:.2f}')
print('observed SGLT1 ligand',next(r for r in chains['7WMV'] if r.resname=='1YI').resname)
for r in [x for x in A if x.resname=='HOH']:
 a=next(iter(r)); ds=np.linalg.norm(L-a.coord,axis=1); print('water-pocket',r.id[1],la[ds.argmin()].name,ds.min())
