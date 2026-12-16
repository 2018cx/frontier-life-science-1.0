import sys,os,time
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
out='/app/data/raw/pubchem';os.makedirs(out,exist_ok=True)
for cid in sys.argv[1:]:
 for typ,ext in [('sdf','sdf'),('property/CanonicalSMILES,IsomericSMILES,InChI,InChIKey,MolecularFormula,MolecularWeight,IUPACName','json')]:
  u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/{typ}'
  for i in range(6):
   try:
    r=requests.get(u,timeout=60);print(cid,typ,r.status_code,len(r.content));
    if r.status_code==200:open(f'{out}/{cid}.{ext}','wb').write(r.content);break
   except Exception as e:print(e);time.sleep(2)
