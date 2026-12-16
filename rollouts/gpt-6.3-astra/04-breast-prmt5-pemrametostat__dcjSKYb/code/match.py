from rdkit import Chem,RDLogger
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
import json,re
RDLogger.DisableLog('rdApp.*')
a=json.load(open('chem'))['PropertyTable']['Properties'][0];print(a)
for l in open('smi'):
 s,k,*_=l.split();
 if len(re.findall('[Cc]',s))!=24 or len(re.findall('[Nn]',s))!=6:continue
 m=Chem.MolFromSmiles(s)
 if m and Chem.MolToInchiKey(m)[:14]==a['InChIKey'][:14]:print(k,s,Chem.MolToInchiKey(m))
print(CalcMolFormula(Chem.MolFromSmiles(a['SMILES'])))
