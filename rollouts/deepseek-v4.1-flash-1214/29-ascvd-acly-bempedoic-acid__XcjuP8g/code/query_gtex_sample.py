import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
for u,p in [('https://gtexportal.org/api/v2/expression/medianGeneExpression',{'gencodeId':'ENSG00000131473.16','datasetId':'gtex_v8','tissueSiteDetailId':['Artery_Coronary','Artery_Aorta','Liver','Muscle_Skeletal']}),
('https://gtexportal.org/api/v2/expression/geneExpression',{'gencodeId':'ENSG00000131473.16','datasetId':'gtex_v8','tissueSiteDetailId':'Artery_Coronary','itemsPerPage':10})]:
 try:
  r=requests.get(u,params=p,timeout=60); print(r.status_code,len(r.content),r.text[:2000])
 except Exception as e: print(type(e).__name__,e)
