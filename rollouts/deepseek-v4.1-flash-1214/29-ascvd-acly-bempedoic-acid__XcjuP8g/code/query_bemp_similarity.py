import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71462327/property/IsomericSMILES,CanonicalSMILES,MolecularFormula,MolecularWeight/JSON',timeout=60); print(r.status_code,r.text)
open('/app/data/raw/etc1002_coa_props.json','wb').write(r.content)
from rdkit import Chem
from rdkit.Chem import rdFMCS
props=r.json()['PropertyTable']['Properties'][0]; s=Chem.MolFromSmiles(props.get('IsomericSMILES') or props['SMILES']); b=Chem.MolFromMolFile('/app/data/raw/bempedoic_acid_3d.sdf',removeHs=False); bh=Chem.RemoveHs(b)
print('heavy atoms',s.GetNumAtoms(),bh.GetNumAtoms()); m=rdFMCS.FindMCS([bh,s],timeout=60); print('MCS',m.numAtoms,m.numBonds,m.smartsString[:500])
