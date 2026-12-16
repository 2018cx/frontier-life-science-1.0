import json
from rdkit import Chem
from rdkit.Chem import inchi
props=json.load(open('data/deucravacitinib_props.json'))['PropertyTable']['Properties'][0]
rcsb=json.load(open('data/LB7_rcsb.json'))['rcsb_chem_comp_descriptor']
pub=Chem.MolFromSmiles(props['ConnectivitySMILES'])
pdb=Chem.MolFromSmiles(rcsb['SMILES'])
pub_ik=inchi.MolToInchiKey(pub)
pdb_ik=rcsb['InChIKey']
out={'pubchem_cid':props['CID'],'pubchem_connectivity_smiles':props['ConnectivitySMILES'],
     'pubchem_nonisotopic_inchikey':pub_ik,'pdb_ligand':rcsb['comp_id'],
     'pdb_smiles':rcsb['SMILES'],'pdb_inchikey':pdb_ik,
     'same_connectivity':pub_ik.split('-')[0]==pdb_ik.split('-')[0],
     'pubchem_published_isomeric_inchikey':props['InChIKey']}
print(json.dumps(out,indent=2))
json.dump(out,open('results/identity.json','w'),indent=2)
