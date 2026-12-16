import dns_patch,requests,json,os
base='https://pubchem.ncbi.nlm.nih.gov/rest/pug'
def j(path):
 r=requests.get(base+path,timeout=180); print(path,r.status_code,len(r.content),r.text[:200]); r.raise_for_status(); return r.json()
c=j('/compound/cid/5070/sids/JSON?sids_type=all')['InformationList']['Information'][0]['SID']
a=j('/assay/aid/501/sids/JSON?sids_type=all')['InformationList']['Information'][0]['SID']
inter=sorted(set(c)&set(a)); print('compound sids',len(c),'assay sids',len(a),'intersection',inter)
active=j('/assay/aid/501/sids/JSON?sids_type=active')['InformationList']['Information'][0]['SID']
inactive=j('/assay/aid/501/sids/JSON?sids_type=inactive')['InformationList']['Information'][0]['SID']
print('active?',set(inter)&set(active),'inactive?',set(inter)&set(inactive))
for sid in inter:
 for p in [f'/assay/sid/{sid}/aid/501/JSON',f'/assay/aid/501/sids/{sid}/JSON',f'/assay/sid/{sid}/aid/501/summary/JSON']:
  r=requests.get(base+p,timeout=60); print(p,r.status_code,len(r.content),r.text[:500]);
  if r.status_code==200: open(f'/app/analysis/data/pubchem_AID501/sid{sid}_{p.split("/")[-1].split("?")[0]}','wb').write(r.content)
json.dump({'compound_sids':c,'assay_sids':a,'intersection':inter,'active_sids':active,'inactive_sids':inactive},open('/app/analysis/results/pubchem_AID501_riluzole_sids.json','w'))
