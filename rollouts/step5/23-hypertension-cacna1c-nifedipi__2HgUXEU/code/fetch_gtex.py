import requests,json,time,pathlib
root=pathlib.Path('/app/data')
s=requests.Session(); s.headers.update({'User-Agent':'evidence-rebuild/1.0'})
def get(url,params):
 for a in range(6):
  try:
   r=requests.get(url,params=params,timeout=(20,120)); r.raise_for_status(); return r.json()
  except Exception as e:
   print('retry',a,type(e).__name__,str(e)[:150],flush=True); time.sleep(2**a)
 raise RuntimeError(url)
tissues=['Artery_Tibial','Artery_Aorta','Artery_Coronary','Heart_Left_Ventricle','Heart_Atrial_Appendage','Muscle_Skeletal','Brain_Cortex','Whole_Blood','Liver','Kidney_Cortex']
expr={}
for tissue in tissues:
 x=get('https://gtexportal.org/api/v2/expression/geneExpression',{'gencodeId':'ENSG00000151067.21','tissueSiteDetailId':tissue,'datasetId':'gtex_v8'})
 expr[tissue]=x
 print(tissue,'items',x.get('paging_info',{}).get('totalNumberOfItems'),'data length',len(x.get('data',[])),flush=True)
 if x.get('data'):
  print(' first item keys',x['data'][0].keys(),'first nested length',len(x['data'][0].get('data',[])),flush=True)
json.dump(expr,open(root/'gtex_CACNA1C_expression_v8.json','w'),indent=2)
eqtl={}
for tissue in ['Artery_Tibial','Artery_Aorta','Artery_Coronary','Heart_Left_Ventricle']:
 x=get('https://gtexportal.org/api/v2/association/singleTissueEqtl',{'gencodeId':'ENSG00000151067.21','tissueSiteDetailId':tissue,'datasetId':'gtex_v8','size':100000})
 eqtl[tissue]=x
 print('eQTL',tissue,x.get('paging_info',{}), 'first',x.get('data',[None])[0] if x.get('data') else None,flush=True)
json.dump(eqtl,open(root/'gtex_CACNA1C_eqtl_v8.json','w'),indent=2)
