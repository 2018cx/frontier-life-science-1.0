from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import NeighborSearch
import glob,os,math,json,pandas as pd,numpy as np
rows=[]
for f in sorted(glob.glob('/app/data/raw/pdb/assembly/*.cif')):
 pdb_id=os.path.basename(f).split('-')[0]
 s=MMCIFParser(QUIET=True).get_structure(pdb_id,f)
 model=s[0]
 atoms=[a for a in model.get_atoms() if a.element!='H']
 ns=NeighborSearch(atoms)
 for c in model:
  for r in c:
   if r.resname!='3MI': continue
   lig_atoms=list(r.get_atoms())
   near=[]
   for a in lig_atoms:
    for b in ns.search(a.coord,4.0,level='A'):
     if b.get_parent().resname=='3MI': continue
     near.append((a,b))
   # unique residue contacts
   res=sorted(set((b.get_parent().get_parent().id,b.get_parent().resname,b.get_parent().id[1],b.get_parent().id[2]) for a,b in near))
   chains=sorted(set(x[0] for x in res))
   # polar contacts <3.5 A between N/O/S atoms
   polar=[]
   for a in lig_atoms:
    for b in ns.search(a.coord,3.5,level='A'):
     if b.get_parent().resname=='3MI': continue
     if a.element in ('N','O','S') and b.element in ('N','O','S'):
      polar.append((a.get_name(),b.get_parent().get_parent().id,b.get_parent().resname,b.get_parent().id[1],b.get_name(),float(np.linalg.norm(a.coord-b.coord))))
   rows.append({'pdb':pdb_id,'ligand_chain':c.id,'ligand_resseq':r.id[1],'n_lig_atoms':len(lig_atoms),'n_contact_atoms':len(set(id(b) for a,b in near)),'n_contact_residues':len(res),'contact_chains':';'.join(chains),'contact_residues':';'.join(f'{x[0]}:{x[1]}{x[2]}' for x in res),'n_polar_contacts':len(polar),'polar_contacts':';'.join(f'{x[0]}-{x[1]}:{x[2]}{x[3]}:{x[4]}={x[5]:.2f}' for x in polar)})
df=pd.DataFrame(rows); df.to_csv('/app/analysis/tables/tafamidis_contacts.tsv',sep='\t',index=False)
print(df[['pdb','ligand_chain','ligand_resseq','n_lig_atoms','n_contact_atoms','n_contact_residues','contact_chains','n_polar_contacts']].to_string(index=False))
print('\nDetailed 3TCT/4HIS/6E72:')
for p in ['3TCT','4HIS','6E72']:
 print('\n',p); print(df[df.pdb==p][['ligand_chain','contact_residues','polar_contacts']].to_string(index=False))
