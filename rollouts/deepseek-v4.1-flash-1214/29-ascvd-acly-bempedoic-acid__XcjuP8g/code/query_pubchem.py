import sys, requests, json, time
sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/bempedoic%20acid'
for suffix in ['/property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula,MolecularWeight/JSON','/synonyms/JSON','/assaysummary/JSON']:
 r=requests.get(base+suffix,timeout=60)
 print(suffix,r.status_code,len(r.content))
 open('/app/data/raw/pubchem_'+suffix.split('/')[1]+'.txt','wb').write(r.content)
 print(r.text[:500])
