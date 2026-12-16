import sys,requests,json,urllib.parse,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for name in ['tafamidis','tafamidis meglumine']:
 u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+urllib.parse.quote(name)+'/cids/JSON'
 r=requests.get(u,timeout=60); print(name,r.status_code,r.text[:1000])
 if r.status_code==200:
  cids=r.json()['IdentifierList']['CID']
  for cid in cids[:3]:
   for prop in ['IUPACName,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey']:
    u2=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/{prop}/JSON'
    rr=requests.get(u2,timeout=60); print(cid,prop,rr.status_code,rr.text[:1500])
   for ext in ['SDF','MOL']:
    u3=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/record/{ext}'
    rr=requests.get(u3,timeout=60); print('record',cid,ext,rr.status_code,len(rr.content));
    if rr.status_code==200: open(f'/app/data/raw/pubchem_{cid}.{ext.lower()}','wb').write(rr.content)
