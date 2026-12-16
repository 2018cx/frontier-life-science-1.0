import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# GTEx v8 median TPM for ACLY by tissue
r=requests.get('https://gtexportal.org/api/v2/expression/medianGeneExpression',params={'gencodeId':'ENSG00000182578.13','tissueSiteDetailId':'','datasetId':'gtex_v8'},timeout=60)
print(r.status_code,len(r.content),r.url); print(r.text[:300]); open('/app/data/raw/gtex_acly_median.json','wb').write(r.content)
