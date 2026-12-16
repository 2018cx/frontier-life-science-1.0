import sys,requests,json,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
def get(u,params=None):
 for i in range(8):
  try:
   r=requests.get(u,params=params,timeout=60)
   if r.status_code==200:return r
  except Exception: pass
  time.sleep(2)
 raise RuntimeError(u)
tissues=json.load(open('/app/data/raw/gtex_tissues.json')); ids=[x['tissueSiteDetailId'] for x in tissues]
out={}
for sym in ['SLC27A2','SLC27A5','SLC27A1','SLC27A4','ACSL1','ACLY']:
 g=get('https://gtexportal.org/api/v2/reference/gene',{'geneId':sym,'datasetId':'gtex_v8'}).json().get('data',[])
 if not g: print(sym,'not found'); continue
 gid=g[0]['gencodeId']; rows=[]
 for i in range(0,len(ids),20):
  params=[('gencodeId',gid),('datasetId','gtex_v8')]+[('tissueSiteDetailId',x) for x in ids[i:i+20]]
  rows += get('https://gtexportal.org/api/v2/expression/medianGeneExpression?'+requests.compat.urlencode(params)).json().get('data',[])
 med={r['tissueSiteDetailId']:r['median'] for r in rows}; out[sym]={'gencodeId':gid,'median':med}
 print(sym,gid,len(med),{k:med.get(k) for k in ['Liver','Muscle_Skeletal','Heart_Left_Ventricle','Whole_Blood','Artery_Aorta','Artery_Coronary','Artery_Tibial','Adipose_Subcutaneous','Kidney_Cortex']})
open('/app/data/raw/gtex_activation_enzymes_median.json','w').write(json.dumps(out,indent=2))
