from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import NeighborSearch
import glob,os,pandas as pd,numpy as np
rows=[]
for f in sorted(glob.glob('/app/data/raw/pdb/assembly/*.cif')):
 pdb=os.path.basename(f).split('-')[0]; s=MMCIFParser(QUIET=True).get_structure(pdb,f); m=s[0]
 atoms=[a for a in m.get_atoms() if a.element!='H']; ns=NeighborSearch(atoms)
 for c in m:
  for r in c:
   if r.resname!='3MI':continue
   near=[]
   for a in r.get_atoms():
    for b in ns.search(a.coord,4.0,level='A'):
     if b.get_parent().resname in ('3MI','HOH','W'):continue
     near.append((a,b))
   res=sorted(set((b.get_parent().get_parent().id,b.get_parent().resname,b.get_parent().id[1]) for a,b in near))
   polar=[]
   for a in r.get_atoms():
    for b in ns.search(a.coord,3.5,level='A'):
     if b.get_parent().resname in ('3MI','HOH','W'):continue
     if a.element in ('N','O','S') and b.element in ('N','O','S'):polar.append((a.get_name(),b.get_parent().get_parent().id,b.get_parent().resname,b.get_parent().id[1],b.get_name(),float(np.linalg.norm(a.coord-b.coord))))
   rows.append({'pdb':pdb,'chain':c.id,'n_protein_contact_residues':len(res),'protein_contact_chains':';'.join(sorted(set(x[0] for x in res))),'protein_contact_residues':';'.join(f'{x[0]}:{x[1]}{x[2]}' for x in res),'n_direct_polar':len(polar),'direct_polar':';'.join(f'{x[0]}-{x[1]}:{x[2]}{x[3]}:{x[4]}={x[5]:.2f}' for x in polar)})
df=pd.DataFrame(rows);df.to_csv('/app/analysis/tables/tafamidis_protein_contacts.tsv',sep='\t',index=False);print(df[['pdb','chain','n_protein_contact_residues','protein_contact_chains','n_direct_polar']].to_string(index=False))
