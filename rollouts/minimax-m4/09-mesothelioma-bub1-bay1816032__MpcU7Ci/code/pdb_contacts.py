from Bio.PDB import PDBParser
import numpy as np,pandas as pd
p=PDBParser(QUIET=True); s=p.get_structure('x','/app/analysis/6F7B.pdb.dat'); c=s[0]['A']
lig=[r for r in c if r.resname=='CVQ'][0]; la=list(lig.get_atoms())
rows=[]
for r in c:
 if r.id[0]!=' ': continue
 for a in r:
  ds=[(float(np.linalg.norm(a.coord-l.coord)),l.name,l.element) for l in la]
  d,lname,lelem=min(ds)
  if d<=4.0: rows.append(dict(protein_chain=c.id,protein_residue=r.resname,protein_resnum=r.id[1],protein_atom=a.name,protein_element=a.element,ligand_atom=lname,ligand_element=lelem,distance_A=d))
df=pd.DataFrame(rows).sort_values('distance_A'); df.to_csv('/app/analysis/pdb6f7b_contacts_4A.csv',index=False)
print('atom contacts',len(df),'unique residues',df.protein_resnum.nunique()); print(df.head(80).to_string(index=False))
# per residue min
r=df.groupby(['protein_resnum','protein_residue']).distance_A.min().reset_index().sort_values('distance_A'); print('\nresidue min'); print(r.to_string(index=False))
