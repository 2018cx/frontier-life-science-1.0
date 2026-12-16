import sys; sys.path.insert(0,'/app/analysis'); import net
import requests, json, time, urllib.parse
out={}
# UniProt reviewed human NOS2
u=requests.get('https://rest.uniprot.org/uniprotkb/search',params={'query':'gene_exact:NOS2 AND organism_id:9606 AND reviewed:true','format':'json','size':10},timeout=60)
print('UNIPROT',u.status_code); out['uniprot']=u.json()
for x in out['uniprot'].get('results',[]):
 print(x['primaryAccession'],x['uniProtkbId'],x.get('sequence',{}).get('length'))
 print([f for f in x.get('features',[]) if f['type'] in ('Active site','Binding site','Metal binding','Mutagenesis','Disulfide bond','Cross-link')][:30])
# PubChem PUG REST identity and structure beclomethasone
for name in ['beclomethasone','beclomethasone dipropionate']:
 r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(name)}/cids/JSON',timeout=60)
 print('PUBCHEM cid',name,r.status_code,r.text[:300])
 if r.ok:
  cid=r.json()['IdentifierList']['CID'][0]
  for endpoint in ['property/MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey/JSON','property/MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey,Title/JSON','SDF']:
   rr=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/{endpoint}',timeout=60)
   if rr.ok:
    print(endpoint, rr.text[:1000]); open(f'/app/analysis/data/beclomethasone_{cid}.sdf','wb').write(rr.content); break
# Beclomethasone synonyms
r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/beclomethasone/synonyms/JSON',timeout=60)
if r.ok: print('SYN',r.text[:3000]);out['synonyms']=r.json()
json.dump(out,open('/app/analysis/data/source_records.json','w'))
