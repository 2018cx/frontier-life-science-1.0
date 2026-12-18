from pathlib import Path
import numpy as np,pandas as pd,json,gemmi,xml.etree.ElementTree as ET
from rdkit import Chem
p=Path('/app/data/raw');out=Path('/app/analysis/tables')
props=json.loads((p/'pubchem_bay.json').read_text())['PropertyTable']['Properties'][0]
pubmol=Chem.MolFromSmiles(props['SMILES'])
assert Chem.MolToInchiKey(pubmol)=='QVOGVAVHOLLLAZ-UHFFFAOYSA-N'
print('PubChem CID 118958833:',props['MolecularFormula'],'heavy atoms',pubmol.GetNumAtoms(),'InChIKey',Chem.MolToInchiKey(pubmol))
cc=gemmi.cif.read(str(p/'CVQ_ccd.cif')).sole_block()
print('CVQ formula',cc.find_value('_chem_comp.formula'),'Shared InChIKey',props['InChIKey'] in cc.find_values('_pdbx_chem_comp_descriptor.descriptor'))
entry=gemmi.cif.read(str(p/'6F7B.cif')).sole_block()
print('BUB1 accession',entry.find_value('_struct_ref.pdbx_db_accession'),'resolution',entry.find_value('_refine.ls_d_res_high'),'R-work',entry.find_value('_refine.ls_R_factor_R_work'),'R-free',entry.find_value('_refine.ls_R_factor_R_free'))
a=entry.get_mmcif_category('_atom_site.')
a['is_ligand']=[x=='CVQ' for x in a['label_comp_id']]
a['is_protein']=[x=='ATOM' for x in a['group_PDB']]
coordinates=np.array([[float(x),float(y),float(z)] for x,y,z in zip(a['Cartn_x'],a['Cartn_y'],a['Cartn_z'])])
rows=[]
for ligand_index in np.where(a['is_ligand'])[0]:
 distances=np.linalg.norm(coordinates[a['is_protein']]-coordinates[ligand_index],axis=1)
 protein_indices=np.where(a['is_protein'])[0]
 for distance in distances:
  j=protein_indices[np.where(distances==distance)[0][0]]
  if distance<=4.0:
   rows.append(dict(ligand_atom=a['label_atom_id'][ligand_index],ligand_element=a['type_symbol'][ligand_index],residue=a['label_comp_id'][j],residue_number=int(a['auth_seq_id'][j]),protein_atom=a['label_atom_id'][j],protein_element=a['type_symbol'][j],distance_A=float(distance)))
contacts=pd.DataFrame(rows).sort_values('distance_A');contacts.to_csv(out/'6F7B_contacts_4A.csv',index=False)
print('ligand heavy atoms',sum(a['is_ligand']),'protein-contact count',len(contacts))
print(contacts.groupby(['residue','residue_number']).distance_A.agg(['count','min']).to_string())
print(contacts.head(12).to_string(index=False))
root=ET.parse(p/'6F7B_validation.xml').getroot()
for el in root.iter():
 if el.attrib.get('resname')=='CVQ':print('Ligand density',el.attrib)
for attr in root.iter('Entry'):
 for k in ['PDB-resolution','PDB-R','PDB-Rfree','PDB-deposition-date','DataCompleteness','Fo_Fc_correlation','EDS_R','DCC_R','PDB-revision-date']:
  if k in attr.attrib:print(k,attr.attrib[k])
