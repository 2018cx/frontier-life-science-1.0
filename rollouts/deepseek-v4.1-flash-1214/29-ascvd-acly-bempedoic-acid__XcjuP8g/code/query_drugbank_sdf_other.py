# Do not use DrugBank; just inspect PubChem parent, ETC1002-CoA and compare exact atom graph to bempedoic acid
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors,Descriptors,rdFMCS
b=Chem.MolFromMolFile('/app/data/raw/bempedoic_acid_3d.sdf',removeHs=False)
# fetch props from saved json
import json
props=json.load(open('/app/data/raw/etc1002_coa_props.json'))['PropertyTable']['Properties'][0]
s=Chem.MolFromSmiles(props.get('IsomericSMILES') or props.get('SMILES'))
print('bempedoic heavy atoms',Chem.RemoveHs(b).GetNumAtoms(),'formula',rdMolDescriptors.CalcMolFormula(b))
print('ETC1002-CoA heavy atoms',s.GetNumAtoms(),'formula',rdMolDescriptors.CalcMolFormula(s),'MW',Descriptors.MolWt(s))
print('coA formula',rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles('SCCNC(=O)CCNC(=O)C(COP(=O)(O)OP(=O)(O)OCC1C(C(C(O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)(N)C1C(O)C(O)C(O)C(O)C1')))
m=rdFMCS.FindMCS([Chem.RemoveHs(b),s],timeout=60); print('MCS atoms',m.numAtoms,'bonds',m.numBonds,'smarts',m.smartsString)
