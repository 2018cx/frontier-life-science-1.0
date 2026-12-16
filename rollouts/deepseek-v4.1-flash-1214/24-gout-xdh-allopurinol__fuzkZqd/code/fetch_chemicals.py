import sys, json, pathlib; sys.path.insert(0,'/app/analysis')
import net_tools,requests; net_tools.arm()
out=pathlib.Path('/app/data/raw'); out.mkdir(parents=True,exist_ok=True)
s=requests.Session()
for name in ['allopurinol','oxypurinol','hypoxanthine','xanthine','uric acid']:
 r=s.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+requests.utils.quote(name,safe='')+'/cids/JSON',timeout=40); r.raise_for_status()
 cid=r.json()['IdentifierList']['CID'][0]
 prop=s.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/Title,MolecularFormula,CanonicalSMILES,IsomericSMILES,InChIKey/JSON',timeout=40); prop.raise_for_status()
 rec=prop.json()['PropertyTable']['Properties'][0]
 (out/f'pubchem_{name.replace(" ","_")}_cid{cid}.json').write_text(json.dumps(rec,indent=2))
 sdf=s.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=2d',timeout=40); sdf.raise_for_status()
 (out/f'pubchem_{name.replace(" ","_")}_cid{cid}.sdf').write_text(sdf.text)
 print(name,cid,rec.get('SMILES'))
