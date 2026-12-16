from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import re, json, os
sdf='/app/data/raw/pubchem_11001318.sdf'
m=Chem.MolFromMolFile(sdf,removeHs=False)
print('pubchem atoms',m.GetNumAtoms(),'heavy',m.GetNumHeavyAtoms(),'formula',rdMolDescriptors.CalcMolFormula(m),'MW',Descriptors.MolWt(m),'canonical',Chem.MolToSmiles(Chem.RemoveHs(m)))
# parse RCSB chem comp CIF key fields
cif=open('/app/data/raw/3MI_3MI.cif').read() if os.path.exists('/app/data/raw/3MI_3MI.cif') else open('/app/data/raw/3MI_3MI.cif')
for key in ['_chem_comp.id','_chem_comp.name','_chem_comp.formula','_chem_comp.pdbx_synonyms']:
 for line in cif.splitlines():
  if line.startswith(key): print(line)
