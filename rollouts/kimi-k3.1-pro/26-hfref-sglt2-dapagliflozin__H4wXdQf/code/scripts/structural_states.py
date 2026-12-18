from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd
from Bio.Align import PairwiseAligner,substitution_matrices
raw='/app/analysis/raw/'
st={id:MMCIFParser(QUIET=True).get_structure(id,raw+id+'.cif')[0]['A'] for id in ['8HEZ','7VSI','7YNJ','7YNK','7YNI']}
def fit(m,f):
 cm=m.mean(0);cf=f.mean(0);u,s,v=np.linalg.svd((m-cm).T@(f-cf));R=u@v
 if np.linalg.det(R)<0: u[:,-1]*=-1;R=u@v
 return R.T,cf-R.T@cm
coords={id:{r.id[1]:r['CA'].coord for r in c if r.id[0]==' ' and 'CA' in r} for id,c in st.items()}
def compare(id, mapper=lambda x:x):
 c2=coords['8HEZ'];c1=coords[id];pairs=[a for a in c2 if mapper(a) in c1]
 f=np.array([c2[a] for a in pairs]);m=np.array([c1[mapper(a)] for a in pairs]);R,t=fit(m,f);m=np.array([R@x+t for x in m])
 r=np.linalg.norm(m-f,axis=1)
 return {'PDB':id,'N_CA':len(f),'RMSD_A':float(np.sqrt((r*r).mean())),'P95_CA_displacement_A':float(np.quantile(r,.95))}
seq=[]
for f in ['P31639','P13866']:
 with open(raw+f+'.fasta') as h:seq.append(''.join(x.strip() for x in h if not x.startswith('>')))
a=PairwiseAligner();a.mode='global';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-.5
A,B=str(a.align(*seq)[0][0]),str(a.align(*seq)[0][1])
map1={};j=k=0
for x,y in zip(A,B):
 if x!='-' and y!='-':map1[j]=k
 if x!='-':j+=1
 if y!='-':k+=1
for id in ['7VSI','7YNJ','7YNK']:
 print(compare(id))
print('7YNI',compare('7YNI',lambda n:map1.get(n-1,9999)+1))
# Pocket lists generated directly using this comparison script to checkpoint all reported values
lig=next(r for r in st['8HEZ'] if r.resname=='LE6')
contact=set()
for res in st['8HEZ']:
 if res.id[0]!=' ':continue
 for atom in res:
  for b in lig:
   if np.linalg.norm(atom.coord-b.coord)<4: contact.add(res.id[1])
print('CONTACTCa_StateDisplacement')
for id in ['7VSI','7YNJ','7YNK']:
 c2=coords['8HEZ'];c1=coords[id];pairs=[r for r in c2 if r in c1];R,t=fit(np.array([c1[r] for r in pairs]),np.array([c2[r] for r in pairs]))
 vals=[(res,np.linalg.norm((R@c1[res]+t)-c2[res])) for res in sorted(contact) if res in c1]
 print(id,'contact n',len(vals),'mean',np.mean([b for a,b in vals]),'max',max([b for a,b in vals]))
