from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors
m=Chem.SDMolSupplier('/app/analysis/omeprazole_cid4594.sdf',removeHs=False)[0]
print('SMILES',Chem.MolToSmiles(Chem.RemoveHs(m),isomericSmiles=True))
print('formula',rdMolDescriptors.CalcMolFormula(m))
print('MW',f'{Descriptors.MolWt(m):.3f}','HBD',Descriptors.NumHDonors(m),'HBA',Descriptors.NumHAcceptors(m),'TPSA',f'{Descriptors.TPSA(m):.2f}')
s=[a for a in m.GetAtoms() if a.GetSymbol()=='S'][0]
print('sulfur atom',s.GetIdx(),'neighbors',[(n.GetSymbol(),str(m.GetBondBetweenAtoms(s.GetIdx(),n.GetIdx()).GetBondType())) for n in s.GetNeighbors()])
