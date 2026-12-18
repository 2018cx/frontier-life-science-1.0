import gemmi,json,csv,os
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
B='/app'
stereo=Chem.MolFromMolFile(B+'/data/raw/PubChem_CID3672_SDF.sdf')
print('PubChem CID3672 ligand SDF header',open(B+'/data/raw/PubChem_CID3672_SDF.sdf').read().splitlines()[:3])
ligand=Chem.RemoveHs(stereo)
print('CID3672 accepted-formula',rdMolDescriptors.CalcMolFormula(ligand),'heavy_atoms',ligand.GetNumAtoms(),'inchikey',Chem.MolToInchiKey(ligand),'stereo_centers',Chem.FindMolChiralCenters(ligand,includeUnassigned=True,useLegacyImplementation=False))
# Model-level contact calculations: no ligand optimization or docking involved.
rows=[];summary=[]
for pdb in ('4PH9','1EQG'):
 sf_path=f'{B}/data/raw/{pdb}-sf.cif'
 sf=gemmi.cif.read(sf_path)
 print(pdb,'structure_factor_file_blocks',len(sf),'structure_factor_file_present', __import__('os').path.getsize(sf_path))
 st=gemmi.read_structure(f'{B}/data/raw/{pdb}.cif');st.setup_entities();st.assign_subchains()
 for ch in st[0]:
  for residue in ch:
   if residue.name!='IBP':continue
   contactset={}
   amino_acids={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
   for li in residue:
    for other in ch:
     if other.name not in amino_acids or other is residue: continue
     for at in other:
      distance=li.pos.dist(at.pos)
      if distance<=3.7:
       rows.append({'pdb':pdb,'chain':ch.name,'residue':residue.seqid.num,'protein_residue':other.name,'protein_number':other.seqid.num,'protein_atom':at.name,'ligand_atom':li.name,'distance_A':round(distance,3)})
       contactset[other.seqid.num]=other.name+str(other.seqid.num)
   r={'pdb':pdb,'chain':ch.name,'ligand_id':residue.seqid.num,'ligand_atoms':len(residue),'ligand_atoms_all_full_occupancy':all(x.occ==1 for x in residue),'min_ligand_B':min(x.b_iso for x in residue),'max_ligand_B':max(x.b_iso for x in residue),'contact_residues_le_3.7A':';'.join(contactset.values())}
   summary.append(r)
   donors=[a for a in residue if a.element.name=='O']
   argne=[a for other in ch for a in other if other.name=='ARG' and a.name=='NE']
   tyrho=[a for other in ch for a in other if other.name=='TYR' and a.name=='OH']
   if argne:print(pdb,ch.name,residue.seqid.num,'nearest Arg.NE-to-ligand O min',min(a.pos.dist(b.pos) for a in argne for b in donors))
   if tyrho:print(pdb,ch.name,residue.seqid.num,'nearest Tyr.OH-to-ligand O min',min(a.pos.dist(b.pos) for a in tyrho for b in donors))
s=pd.DataFrame(summary);s.to_csv(B+'/analysis/tables/structure_ligand_summary.csv',index=False)
pd.DataFrame(rows).to_csv(B+'/analysis/tables/structure_contacts.csv',index=False)
print(s.to_string(index=False))
# All individual distances in this report are nearest O-ligand to the specified donor atom; an anisotropic distance between full residues is not a bond order.
print('Read drug SDF through CID3672; full drug and IBP have 13 carbons,2 oxygens. B factors are not independent quality replicates.')
print('shortest contacts')
print(pd.DataFrame(rows).sort_values(['pdb','chain','distance_A']).groupby(['pdb','chain']).head(10).to_string(index=False))
# Follow listed link sequence refs with the "3-d nearby residue" length and atom name.
