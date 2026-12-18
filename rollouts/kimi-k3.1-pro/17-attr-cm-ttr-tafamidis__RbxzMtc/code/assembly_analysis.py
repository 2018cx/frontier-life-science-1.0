import gemmi,numpy as np,json,pandas as pd
from pathlib import Path
root=Path('/app')
def xyz(frame):return frame[['x','y','z']].to_numpy(dtype=float)
def contact_summary(lig,protein,operator='asymmetric_unit'):
 rows=[]
 for _,l in lig.iterrows():
  lcoords=l[['x','y','z']].to_numpy(dtype=float);pcoords=xyz(protein);dist=np.linalg.norm(pcoords-lcoords,axis=1)
  row=protein.iloc[dist.argmin()]
  if dist.min()<4.0:rows.append({'operator':operator,'ligand_chain':l['chain'],'ligand_resid':int(l['resid']),'chain':row['chain'],'residue':row['residue'],'resid':int(row['resid']),'distance':dist.min()})
 return rows
results={}
for pdb in ['3TCT','4HIS']:
 doc=gemmi.cif.read(str(root/'data/structures'/f'{pdb}.cif'))[0]
 s=gemmi.make_structure_from_block(doc)
 # Transform through the mmCIF assembly interface; source atom coordinates/auth labels retained by gemmi.
 s.assemblies=[]
 raise_state=False
