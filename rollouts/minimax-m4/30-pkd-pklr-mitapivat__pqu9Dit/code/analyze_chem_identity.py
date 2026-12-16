#!/usr/bin/env python3
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, Crippen, Lipinski
import json
m=Chem.SDMolSupplier('/app/data/raw/pubchem_mitapivat_2d.sdf',removeHs=False)[0]
print('PUBCHEM_CID',59634741)
print('SMILES',Chem.MolToSmiles(m))
print('INCHIKEY',Chem.MolToInchiKey(m))
print('FORMULA',rdMolDescriptors.CalcMolFormula(m))
print('MOLWT',Descriptors.MolWt(m))
print('LOGP',Crippen.MolLogP(m))
print('HBD',Lipinski.NumHDonors(m),'HBA',Lipinski.NumHAcceptors(m),'ROT',Lipinski.NumRotatableBonds(m),'HEAVY',m.GetNumHeavyAtoms())
r=json.load(open('/app/data/raw/pdb/chemcomp_WV2.json'))
print('RCSB_WV2_NAME',r['chem_comp']['name'])
print('RCSB_WV2_FORMULA',r['chem_comp']['formula'])
print('RCSB_WV2_INCHIKEY',r['rcsb_chem_comp_descriptor']['InChIKey'])
print('INCHIKEY_MATCH',Chem.MolToInchiKey(m)==r['rcsb_chem_comp_descriptor']['InChIKey'])
print('FORMULA_MATCH',rdMolDescriptors.CalcMolFormula(m)==r['chem_comp']['formula'].replace(' ',''))
