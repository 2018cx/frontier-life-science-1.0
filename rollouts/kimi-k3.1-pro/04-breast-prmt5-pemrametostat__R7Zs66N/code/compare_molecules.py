from rdkit import Chem
import pathlib,collections,requests,json
root=pathlib.Path('/app/analysis/structure_9mgl')
with open('/app/analysis/structure_9mgl/A1BLM_ideal.sdf','rb') as f:text=f.read()
f=root/"A1BLM_ideal.sdf"
with f.open("rb") as handle: s=Chem.ForwardSDMolSupplier(handle,removeHs=False,sanitize=True)
m=next(s)
m=Chem.RemoveHs(m)
pub=Chem.SDMolSupplier('/app/analysis/pemrametostat_pubchem.sdf',removeHs=False,sanitize=True)[0]
pub=Chem.RemoveHs(pub)
for name,mol in [('PDB_ideal',m),('PubChem_CID90241742',pub)]:
 print(name,'FORMULA',Chem.rdMolDescriptors.CalcMolFormula(mol),'SMILES',Chem.MolToSmiles(mol),'INCHIKEY',Chem.MolToInchiKey(mol))
print('MATCH',Chem.MolToSmiles(m)==Chem.MolToSmiles(pub),'SUBSTRUCTURE',m.HasSubstructMatch(pub) and pub.HasSubstructMatch(m))
print('EXACT_ATOM_BY_ATOM_MATCH',m.HasSubstructMatch(pub,useChirality=True) and pub.HasSubstructMatch(m,useChirality=True))
assert Chem.MolToSmiles(m)==Chem.MolToSmiles(pub)
print('MATCHED_STEREOCHEMISTRY')
