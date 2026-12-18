import requests,json
out={}
for sym,gid in [('ADRB2','ENSG00000169252.5'),('ADRB1','ENSG00000043591.5'),('CHRM3','ENSG00000133019.6')]:
 try:
  r=requests.get('https://gtexportal.org/api/v2/expression/medianGeneExpression',params={'gencodeId':gid,'datasetId':'gtex_v8'},timeout=30)
  if r.status_code!=200: print(sym,'status',r.status_code); continue
  d=r.json()['data']; sel={x['tissueSiteDetailId']:x['median'] for x in d if x['tissueSiteDetailId'] in ['Lung','Heart_Left_Ventricle','Muscle_Skeletal','Artery_Aorta','Cells_Cultured_fibroblasts']}
  out[sym]={'selected':sel,'max_tpm':max(x['median'] for x in d),'max_tissue':max(d,key=lambda x:x['median'])['tissueSiteDetailId'],'lung_rank':next((i+1 for i,x in enumerate(sorted(d,key=lambda x:x['median'],reverse=True)) if x['tissueSiteDetailId']=='Lung'),None)}
 except Exception as e: out[sym]={'error':repr(e)}
print(json.dumps(out,indent=2)); json.dump(out,open('/app/analysis/output/gtex_compare.json','w'),indent=2)
