from Bio.PDB import MMCIFParser
import pandas as pd,numpy as np
D='/app/data/pdb'; rows=[]
for sid in ['9GZ2','9GZ1','9YP9','9YR7','8QYR','8QYQ']:
 st=MMCIFParser(QUIET=True).get_structure(sid,f'{D}/{sid}.cif');m=next(iter(st))
 for ch in m:
  for r in ch:
   if r.resname=='XB2':
    at=[a for a in r if a.element!='H']
    rows.append({'entry':sid,'chain':ch.id,'resseq':r.id[1],'n_atoms':len(at),'mean_B':float(np.mean([a.bfactor for a in at])),'min_B':float(np.min([a.bfactor for a in at])),'max_B':float(np.max([a.bfactor for a in at])),'mean_occupancy':float(np.mean([a.occupancy for a in at]))})
df=pd.DataFrame(rows);df.to_csv('/app/data/ligand_bfactors.tsv',sep='\t',index=False);print(df.to_string(index=False))
