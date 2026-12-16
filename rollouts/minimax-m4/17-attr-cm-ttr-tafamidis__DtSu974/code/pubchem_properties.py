import sys,requests,json
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
cid=11001318
u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IUPACName,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey/JSON'
r=requests.get(u,timeout=60); print(r.status_code,r.text); open('/app/data/raw/pubchem_11001318_properties.json','w').write(r.text)
