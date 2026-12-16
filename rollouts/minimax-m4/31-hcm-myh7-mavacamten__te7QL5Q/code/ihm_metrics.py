"""Coordinate-derived inter-head metrics for human MYH7 IHM structures.

The metric is descriptive: heavy-chain A/B residue contacts and motor-domain
centroid distance.  It does not assume a functional state from an entry title.
"""
from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd,os
D='/app/data/pdb'
ids=['9GZ1','9YP9','9YR7','9TPJ','9TPK','9TPL','9YOP','9YRG','9GZ2','31GZ','31GY']
std=set(['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL','M3L','MLY'])
def heavy_atoms(res): return [a for a in res if a.element!='H']
def res_coords(res): return np.array([a.coord for a in heavy_atoms(res)])
rows=[]
for sid in ids:
 try: st=MMCIFParser(QUIET=True).get_structure(sid,f'{D}/{sid}.cif'); m=next(iter(st))
 except Exception as e: print('ERR',sid,e); continue
 # choose chains with >=700 protein residues
 chains={}
 for ch in m:
  rs=[r for r in ch if r.id[0]==' ' and r.resname in std]
  if len(rs)>=600: chains[ch.id]=rs
 if len(chains)<2:
  rows.append({'entry':sid,'n_heavy_chains':len(chains),'note':'single heavy chain or no pair'}); continue
 ids2=sorted(chains)[:2]; A=chains[ids2[0]]; B=chains[ids2[1]]
 # restrict motor residues by auth seq <=800
 Am=[r for r in A if r.id[1]<=800]; Bm=[r for r in B if r.id[1]<=800]
 ca=np.array([r['CA'].coord for r in Am if 'CA' in r]); cb=np.array([r['CA'].coord for r in Bm if 'CA' in r])
 centroid=float(np.linalg.norm(ca.mean(0)-cb.mean(0)))
 # residue pair contacts using all heavy atoms, 8A
 ncontact=0; npairs=0; min_d=1e9
 for ra in Am:
  xa=res_coords(ra)
  for rb in Bm:
   xb=res_coords(rb)
   d=np.sqrt(((xa[:,None,:]-xb[None,:,:])**2).sum(2)).min()
   min_d=min(min_d,float(d))
   npairs+=1
   if d<=8: ncontact+=1
 rows.append({'entry':sid,'heavy_chains':','.join(ids2),'n_motor_residues_A':len(Am),'n_motor_residues_B':len(Bm),'centroid_distance_A':centroid,'residue_pairs_within_8A':ncontact,'min_interhead_distance_A':min_d,'n_pairs':npairs,'fraction_pairs_within_8A':ncontact/npairs})
df=pd.DataFrame(rows); df.to_csv('/app/data/ihm_interhead_metrics.tsv',sep='\t',index=False); print(df.to_string(index=False))
