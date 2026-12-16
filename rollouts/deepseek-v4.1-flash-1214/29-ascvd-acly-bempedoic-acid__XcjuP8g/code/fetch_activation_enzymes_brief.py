import sys,requests,json,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
tissues=json.load(open('/app/data/raw/gtex_tissues.json')); ids=[x['tissueSiteDetailId'] for x in tissues]
out={}
def retry(fn,n=6):
 for i in range(n):
  try:return fn()
  except Exception as e: time.sleep(2)
 raise RuntimeError('fail')
for sym in ['SLC27A2','SLC27A5','SLC27A1']:
 g=retry(lambda: requests.get('https://gtexportal.org/api/v2/reference/gene',params={'geneId':sym,'datasetId':'gtex_v8'},timeout=60)).json().get('data',[])
 if not g: print(sym,'not found'); continue
 gid=g[0]['gencodeId']; rows=[]
 for i in range(0,len(ids),20):
  params=[('gencodeId',gid),('datasetId','gtex_v8')]+[('tissueSiteDetailId',x) for x in ids[i:i+20]]
  rr=retry(lambda: requests.get('https://gtexportal.org/api/v2/expression/medianGeneExpression?'+requests.compat.urlencode(params),timeout=60)); rows += rr.json().get('data',[])
 med={r['tissueSiteDetailId']:r['median'] for r in rows}; out[sym]={'gencodeId':gid,'median':med}; print(sym,gid,len(med),{k:med.get(k) for k in ['Liver','Muscle_Skeletal','Heart_Left_Ventricle','Whole_Blood','Artery_Aorta','Artery_Coronary','Artery_Tibial','Adipose_Subcutaneous','Kidney_Cortex']},flush=True)
open('/app/data/raw/gtex_activation_enzymes_median.json','w').write(json.dumps(out,indent=2))
