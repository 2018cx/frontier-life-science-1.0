import sys,json,urllib.parse,time,os
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
name='deucravacitinib'
for u in ['https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+urllib.parse.quote(name)+'/property/CanonicalSMILES,IsomericSMILES,IUPACName,MolecularFormula,MolecularWeight,InChIKey/JSON','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+urllib.parse.quote(name)+'/cids/JSON']:
 r=requests.get(u,timeout=60);print(r.status_code,len(r.content),r.text[:1000]);open('/app/analysis/pubchem_'+str(len(r.content))+'.json','wb').write(r.content)
