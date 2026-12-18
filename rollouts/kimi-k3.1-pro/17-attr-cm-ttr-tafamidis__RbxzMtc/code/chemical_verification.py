import pandas as pd,json,gemmi,numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
p=json.load(open('/app/data/pubchem_tafamidis.json'))['PropertyTable']['Properties'][0]
m=Chem.MolFromSmiles(p['SMILES']);print('PubChem formula',p['MolecularFormula'],'calculated from SMILES',rdMolDescriptors.CalcMolFormula(m),'unique heavy atoms',m.GetNumHeavyAtoms())
for pdb in ['3TCT','4HIS']:
 print(pdb)
 d=gemmi.cif.read('/app/data/core/'+pdb+'.cif')[0];st=gemmi.read_structure('/app/data/core/'+pdb+'.cif')
 labels={str(row[0]):str(row[1]) for row in d.find('_chem_comp.',['id','formula'])}; print('3MI deposited formula',labels.get('3MI'))
 # Atomic symbol tally repeated for information: supplied mmCIF includes hydrogen/alternate locations.
 at=[(str(row[0]),str(row[1]),str(row[2]),str(row[3]),str(row[4])) for row in d.find('_atom_site.',['label_comp_id','type_symbol','label_alt_id','auth_asym_id','auth_seq_id'])]
 print('ligand atom composition all records',pd.Series(r[1] for r in at if r[0]=='3MI').value_counts().to_dict())
 print('assembly copy data saved',str(st.assemblies))
