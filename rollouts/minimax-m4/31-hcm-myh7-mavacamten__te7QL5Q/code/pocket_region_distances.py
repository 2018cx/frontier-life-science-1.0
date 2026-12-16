from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd
DATA='/app/data/pdb'
regions={'ATP_binding_site_178_185':(178,185),'actin_binding_655_677':(655,677),'actin_binding_757_771':(757,771),'motor_domain_85_778':(85,778)}
def coords(r): return np.array([a.coord for a in r if a.element!='H'])
def md(a,b):
 x=coords(a);y=coords(b)
 if len(x)==0 or len(y)==0:return np.nan
 return float(np.sqrt(((x[:,None,:]-y[None,:,:])**2).sum(2)).min())
rows=[]
for sid in ['9GZ2','9GZ1','9YP9','9YR7']:
 st=MMCIFParser(QUIET=True).get_structure(sid,f'{DATA}/{sid}.cif'); m=next(iter(st))
 for ch in m:
  lig=[r for r in ch if r.resname=='XB2']
  if not lig: continue
  l=lig[0]
  # only same-chain protein
  prot=[r for r in ch if r.id[0]==' ']
  for name,(a,b) in regions.items():
   ds=[md(l,r) for r in prot if a<=r.id[1]<=b]
   rows.append({'entry':sid,'chain':ch.id,'region':name,'n_residues':len(ds),'min_distance_A':min(ds) if ds else np.nan,'mean_min_distance_A':float(np.mean(ds)) if ds else np.nan})
df=pd.DataFrame(rows); df.to_csv('/app/data/pocket_region_distances.tsv',sep='\t',index=False); print(df.to_string(index=False))
