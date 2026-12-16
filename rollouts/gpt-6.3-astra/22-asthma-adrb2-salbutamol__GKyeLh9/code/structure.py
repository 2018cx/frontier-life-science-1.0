import numpy as np,gzip
from Bio import Align,SeqIO,PDB
from scipy.spatial.distance import cdist
from scipy.ndimage import map_coordinates
from rdkit import Chem
for fn in ['68H.sdf','sal.sdf']:
 mol=Chem.MolFromMolFile(fn);print(fn,Chem.MolToSmiles(mol),Chem.MolToSmiles(mol,isomericSmiles=False))
def load(k):return PDB.PDBParser(QUIET=True).get_structure(k,k+'.pdb')[0]
def atoms(c):return [a for r in c if r.id[0]==' ' for a in r if a.element!='H']
def xyz(a):return np.array([i.coord for i in a])
s=load('7DHI');r=s['R'];l=list(r['H_68H',401,' ']);a=atoms(r);d=cdist(xyz(a),xyz(l));b2,b1=[str(SeqIO.read(fn,'fasta').seq) for fn in ['beta2','beta1']];al=Align.PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5).align(b2,b1)[0];p=dict(zip(*al.indices));
for cutoff in [4,5]:
 ids=sorted({i.parent.id[1] for i,t in zip(a,d.min(1)) if t<=cutoff});print(cutoff,len(ids),[b2[i-1]+str(i)+'/'+b1[p[i-1]]+str(p[i-1]+1) for i in ids])
for i,j in zip(*np.where(d<3.6)):
 if a[i].element in ['N','O'] and l[j].element in ['N','O']:print(a[i].parent.resname,a[i].parent.id[1],a[i].name,l[j].name,round(d[i,j],2))
for k in ['7DHI','7DHR','3SN6','2RH1']:
 t=load(k);u=t['A' if k=='2RH1' else 'R'];print(k,'CA131-272',u[131]['CA']-u[272]['CA']);
 if k!='2RH1':print('G alpha interface receptor residues',len({i.parent.id for i,v in zip(atoms(u),cdist(xyz(atoms(u)),xyz(atoms(t['A']))).min(1)) if v<4}))
b=gzip.open('density.gz').read();v=np.frombuffer(b,'<f4',offset=1024).reshape((184,)*3);v=(v-v.mean())/v.std();f=lambda y:map_coordinates(v,(y[...,::-1]/1.014).T,order=1);print('map ligand',f(xyz(l)).round(2),'mean',f(xyz(l)).mean());rng=np.random.default_rng(45);dirs=rng.normal(size=(1000,3));dirs/=np.linalg.norm(dirs,axis=1)[:,None];print('4A shifts',np.percentile(f(xyz(l)[None,:,:]+4*dirs[:,None,:]).mean(0),[5,50,95,100]))
