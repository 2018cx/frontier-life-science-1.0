import requests,json,os
fil='/app/data/gdc_rppa_manifest.json'
filters={'op':'and','content':[
 {'op':'in','content':{'field':'cases.project.project_id','value':['TCGA-BRCA']}},
 {'op':'in','content':{'field':'data_category','value':['Proteome Profiling']}},
 {'op':'in','content':{'field':'cases.samples.sample_type','value':['Primary Tumor','Solid Tissue Normal']}},
]}
params={'filters':json.dumps(filters),'size':2000,'format':'JSON','fields':'file_id,file_name,cases.submitter_id,cases.samples.sample_type,data_type'}
for i in range(4):
 try:
  r=requests.get('https://api.gdc.cancer.gov/files',params=params,timeout=60); r.raise_for_status(); break
 except Exception as e:
  print('retry',e); import time; time.sleep(2)
hits=r.json()['data']['hits']
print('hits',len(hits))
json.dump(hits,open(fil,'w'))
# download only relevant? Fetch one file to see format
import io
for method in ['post']:
 ids=[h['file_id'] for h in hits[:5]]
 try:
  rr=requests.post('https://api.gdc.cancer.gov/data',json={'ids':ids},timeout=60)
  print('data post',rr.status_code,len(rr.content),rr.text[:300])
  open('/app/data/rppa_test.zip','wb').write(rr.content)
 except Exception as e: print('err',e)
