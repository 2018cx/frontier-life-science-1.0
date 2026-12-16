"""Compare protein contacts of mavacamten (XB2) and omecamtiv (2OW)."""
from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd
DATA='/app/data/pdb'
ids=['9GZ2','31GY','9YP4','9YRH','4PA0','8QYU']
protein=set(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL','M3L','MLY','MSE','CRO'])
def coords(r): return np.array([a.coord for a in r if a.element!='H'])
def md(a,b):
 x=coords(a);y=coords(b)
 if len(x)==0 or len(y)==0:return np.nan
 return float(np.sqrt(((x[:,None,:]-y[None,:,:])**2).sum(2)).min())
rows=[]
for sid in ids:
 st=MMCIFParser(QUIET=True).get_structure(sid,f'{DATA}/{sid}.cif'); m=next(iter(st))
 allr=[(c,r) for c in m for r in c]
 prot=[(c,r) for c,r in allr if r.resname in protein and r.id[0]==' ']
 for c,l in allr:
  if l.resname not in ('XB2','2OW'): continue
  near=[]
  for pc,r in prot:
   d=md(l,r)
   if np.isfinite(d) and d<=4.0: near.append((d,pc.id,r.resname,r.id[1]))
  for d,pc,rn,pos in sorted(near): rows.append({'entry':sid,'ligand':l.resname,'ligand_chain':c.id,'protein_chain':pc,'resname':rn,'resseq':pos,'distance_A':d})
df=pd.DataFrame(rows)
df.to_csv('/app/data/ligand_pocket_contacts.tsv',sep='\t',index=False)
for (sid,lig),x in df.groupby(['entry','ligand']):
 print('\n',sid,lig,'n',len(x))
 print(x[['protein_chain','resname','resseq','distance_A']].to_string(index=False))
# overlap sets
sets={}
for (sid,lig),x in df.groupby(['entry','ligand']): sets[(sid,lig)]=set(zip(x.resname,x.resseq))
for a,b in [(('9GZ2','XB2'),('31GY','2OW')),(('9GZ2','XB2'),('9YP4','2OW')),(('9GZ2','XB2'),('4PA0','2OW'))]:
 if a in sets and b in sets:
  print('\nOVERLAP',a,b,'n',len(sets[a]),len(sets[b]),'intersection',len(sets[a]&sets[b]),'jaccard',len(sets[a]&sets[b])/len(sets[a]|sets[b]),'onlyA',sorted(sets[a]-sets[b]),'onlyB',sorted(sets[b]-sets[a]))
