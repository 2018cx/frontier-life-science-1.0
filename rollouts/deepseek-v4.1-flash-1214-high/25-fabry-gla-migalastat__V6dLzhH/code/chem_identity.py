import requests,json
from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors
pc=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/cids/JSON',timeout=30);pc.raise_for_status();cid=pc.json()['IdentifierList']['CID'][0]
sdf=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF',timeout=30);sdf.raise_for_status();open('/app/analysis/migalastat_pubchem.sdf','wb').write(sdf.content)
rc=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/DGJ',timeout=30);rc.raise_for_status();open('/app/analysis/DGJ_chemcomp.json','w').write(rc.text)
r=rc.json(); p=json.loads(pc.text); open('/app/analysis/pubchem_migalastat_cids.json','w').write(pc.text)
m1=Chem.MolFromMolBlock(sdf.text); desc=r['rcsb_chem_comp_descriptor']; m2=Chem.MolFromSmiles(desc['SMILES_stereo'])
res={'pubchem_name':'migalastat','pubchem_cid':cid,'pubchem_formula':rdMolDescriptors.CalcMolFormula(m1),'rcsb_comp_id':'DGJ','rcsb_formula':r['chem_comp']['formula'],'pubchem_inchikey':inchi.MolToInchiKey(m1),'rcsb_inchikey':inchi.MolToInchiKey(m2),'rcsb_stereo_smiles':desc['SMILES_stereo'],'same_inchikey':inchi.MolToInchiKey(m1)==inchi.MolToInchiKey(m2)}
json.dump(res,open('/app/analysis/chem_identity.json','w'),indent=2);print(res)
