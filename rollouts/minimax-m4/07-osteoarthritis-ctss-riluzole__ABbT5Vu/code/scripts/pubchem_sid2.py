import dns_patch,requests,json
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
for p in ['/assay/aid/501/sids/JSON','/assay/aid/501/sids/JSON?sids_type=active','/assay/aid/501/sids/JSON?sids_type=inactive','/assay/aid/501/sids/JSON?sids_type=all','/assay/aid/501/sid/10139/JSON']:
 r=requests.get(base+p,timeout=120); print(p,r.status_code,len(r.content),r.text[:300]); open('/tmp/'+p.split('/')[-1].split('?')[0].replace('.','_')+str(len(p))+'.out','wb').write(r.content)
