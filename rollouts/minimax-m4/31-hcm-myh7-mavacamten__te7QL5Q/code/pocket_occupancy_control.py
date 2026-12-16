"""Check whether the pocket is empty in the matched human apo structure."""
from Bio.PDB import MMCIFParser
import numpy as np,pandas as pd
D='/app/data/pdb'; pocket=[164,167,168,666,710,711,712,713,721,722,770,774]
rows=[]
for sid in ['31GZ','9GZ2','31GY']:
 st=MMCIFParser(QUIET=True).get_structure(sid,f'{D}/{sid}.cif');m=next(iter(st)); ch=m['A']
 prot=[r for r in ch if r.id[0]==' ' and r.id[1] in pocket]
 for c in m:
  for r in c:
   if r.id[0]==' ' or r.resname=='HOH': continue
   x=np.array([a.coord for a in r if a.element!='H']); ds=[]
   for pr in prot:
    y=np.array([a.coord for a in pr if a.element!='H']); ds.append(np.sqrt(((x[:,None,:]-y[None,:,:])**2).sum(2)).min())
   rows.append({'entry':sid,'chain':c.id,'ligand':r.resname,'resseq':r.id[1],'min_distance_to_pocket_A':float(min(ds))})
df=pd.DataFrame(rows);df.to_csv('/app/data/pocket_occupancy_control.tsv',sep='\t',index=False);print(df.to_string(index=False))
