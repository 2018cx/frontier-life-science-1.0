import json
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, inchi
files={
 'PubChem CID 44205240':'raw/pubchem/baricitinib_44205240_2d.sdf',
 'RCSB CCD 3JW ideal':'raw/structure/3JW_ideal.sdf',
}
out={}
for label,f in files.items():
 m=Chem.MolFromMolFile(f,removeHs=False)
 if m is None: raise SystemExit(f'failed {f}')
 out[label]={
  'file':f,
  'canonical_smiles':Chem.MolToSmiles(m,isomericSmiles=True,canonical=True),
  'inchi_key':inchi.MolToInchiKey(m),
  'formula':rdMolDescriptors.CalcMolFormula(m),
  'molecular_weight':Descriptors.MolWt(m),
  'heavy_atoms':m.GetNumHeavyAtoms(),
  'formal_charge':Chem.GetFormalCharge(m),
 }
print(json.dumps(out,indent=2,sort_keys=True))
open('tables/baricitinib_chemical_identity.json','w').write(json.dumps(out,indent=2,sort_keys=True))
