import json
from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors
pub={}
for label,path in [('baloxavir_or_acid','/app/analysis/raw/pubchem_baloxavir.json'),('baloxavir_marboxil','/app/analysis/raw/pubchem_baloxavir_marboxil.json')]:
    p=json.load(open(path))['PropertyTable']['Properties'][0]
    m=Chem.MolFromSmiles(p['SMILES']); pub[label]=m
    print(label,'CID',p['CID'],'formula',rdMolDescriptors.CalcMolFormula(m),'MW',round(Descriptors.MolWt(m),2),'canonical_isomeric',Chem.MolToSmiles(m,isomericSmiles=True))
e=next(x for x in Chem.SDMolSupplier('/app/analysis/raw/E4Z_ideal.sdf',removeHs=True) if x is not None)
print('PDB_E4Z','formula',rdMolDescriptors.CalcMolFormula(e),'MW',round(Descriptors.MolWt(e),2),'canonical_isomeric',Chem.MolToSmiles(e,isomericSmiles=True))
for k,m in pub.items(): print('E4Z_exact_graph_match',k,Chem.MolToSmiles(e,isomericSmiles=True)==Chem.MolToSmiles(m,isomericSmiles=True))
