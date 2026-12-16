import dns_patch, requests, json, os
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
out='/app/analysis/structures'
def get(path,params=None):
 r=requests.get(base+path,params=params,timeout=60); print(path,r.status_code,len(r.content),r.url); return r
r=get('/compound/name/riluzole/cids/JSON'); open('/app/analysis/results/pubchem_riluzole_cids.json','wb').write(r.content); print(r.text)
cid=str(json.loads(r.content)['IdentifierList']['CID'][0])
for typ in ['2d','3d']:
 r=get(f'/compound/cid/{cid}/SDF',{'record_type':typ}); open(f'{out}/riluzole_{typ}.sdf','wb').write(r.content)
for path,name in [(f'/compound/cid/{cid}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey,IUPACName/JSON','pubchem_riluzole_props.json'),(f'/compound/cid/{cid}/aids/JSON','pubchem_riluzole_aids.json'),('/assay/target/geneid/1520/aids/JSON','pubchem_ctss_geneid1520_aids.json')]:
 r=get(path); open('/app/analysis/results/'+name,'wb').write(r.content); print(r.text[:1000])
