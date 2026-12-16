import sys,json;sys.path.insert(0,'/app/analysis');import net_tools,requests;net_tools.arm()
s=requests.Session()
urls=[
'https://gtexportal.org/api/v2/reference/gene?gencodeId=ENSG00000158125',
'https://gtexportal.org/api/v2/reference/gene?geneId=XDH',
'https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000158125.13&datasetId=gtex_v8&tissueSiteDetailId=Liver&itemsPerPage=5',
'https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90013862',
]
for u in urls:
 r=s.get(u,timeout=60);print('\n',r.status_code,len(r.content),u);print(r.text[:1000])
