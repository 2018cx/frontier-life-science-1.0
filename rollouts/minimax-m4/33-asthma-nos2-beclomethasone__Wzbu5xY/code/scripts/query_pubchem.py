import sys,json,requests,time
sys.path.insert(0,'/app/analysis/scripts')
from netutil import install_dns_map
install_dns_map()
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
names=['beclomethasone','beclometasone','beclomethasone dipropionate','beclometasone dipropionate']
for name in names:
 r=requests.get(f'{base}/compound/name/{requests.utils.quote(name)}/cids/JSON',timeout=60)
 print(name,r.status_code,r.text[:500])
 if r.ok:
  cid=r.json()['IdentifierList']['CID'][0]
  for path in [f'compound/cid/{cid}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,IUPACName/JSON',
               f'compound/cid/{cid}/sids/JSON',
               f'compound/cid/{cid}/aids/JSON']:
   q=requests.get(f'{base}/{path}',timeout=60); print(' ',path,q.status_code,len(q.content),q.text[:300].replace('\n',' '))
   if q.ok: json.dump(q.json(),open('/app/analysis/metadata/pubchem_'+str(cid)+'_'+path.split('/')[-2]+'.json','w'),indent=2)
  time.sleep(.4)
