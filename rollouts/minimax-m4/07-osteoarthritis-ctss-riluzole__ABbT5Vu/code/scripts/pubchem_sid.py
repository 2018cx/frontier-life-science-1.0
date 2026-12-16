import dns_patch,requests,json
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
paths=[
 '/compound/cid/5070/sids/JSON',
 '/compound/cid/5070/sids/JSON?sids_type=active',
 '/compound/cid/5070/sids/JSON?sids_type=inactive',
 '/compound/cid/5070/sids/JSON?sids_type=all',
 '/assay/aid/501/cids/JSON',
 '/assay/aid/501/cids/JSON?cids_type=active',
]
for p in paths:
 r=requests.get(base+p,timeout=60); print(p,r.status_code,len(r.content),r.text[:300])
