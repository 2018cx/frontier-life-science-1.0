import dns_patch, requests, os
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
out='/app/analysis/data/pubchem_AID501'
os.makedirs(out,exist_ok=True)
for path,name in [('/assay/aid/501/JSON','aid501.json'),('/assay/aid/501/summary/JSON','aid501_summary.json'),('/assay/aid/501/csv','aid501.csv')]:
 r=requests.get(base+path,timeout=120); print(path,r.status_code,len(r.content),r.headers.get('content-type')); open(os.path.join(out,name),'wb').write(r.content); print(r.text[:1500])
