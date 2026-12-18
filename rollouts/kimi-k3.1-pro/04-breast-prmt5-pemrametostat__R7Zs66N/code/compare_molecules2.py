from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from pathlib import Path
root=Path('/app/analysis/structure_9mgl')
f=root/'A1BLM_ideal.sdf'
with f.open('rb') as handle:
 m=Chem.RemoveHs(next(Chem.ForwardSDMolSupplier(handle,removeHs=False,sanitize=True)))
with open('/app/analysis/pemrametostat_pubchem.sdf','rb') as handle:
 pub=Chem.RemoveHs(next(Chem.ForwardSDMolSupplier(handle,removeHs=False,sanitize=True)))
for name,mol in [('PDB_ideal_A1BLM',m),('PubChem_CID90241742',pub)]:
 print(name,'FORMULA',rdMolDescriptors.CalcMolFormula(mol),'SMILES',Chem.MolToSmiles(mol),'INCHIKEY',Chem.MolToInchiKey(mol))
print('STEREO_GRAPH_MATCH',Chem.MolToSmiles(m)==Chem.MolToSmiles(pub))
assert Chem.MolToSmiles(m)==Chem.MolToSmiles(pub)
