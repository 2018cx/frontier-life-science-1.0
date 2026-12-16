import sys,time,json
from pathlib import Path
sys.path.insert(0,'/app/analysis');import net,requests
out=Path('/app/analysis/gtex');out.mkdir(exist_ok=True)
s=requests.Session()
def get(u,p):
 for a in range(10):
  try:
   r=s.get(u,params=p,timeout=60);r.raise_for_status();return r.json()
  except Exception as e: print('retry',p.get('tissueSiteDetailId'),a,type(e).__name__);time.sleep(1)
 raise RuntimeError(p)
tissues=['Heart_Left_Ventricle','Heart_Right_Ventricle','Nerve_Tibial','Liver']
for t in tissues:
 p={'datasetId':'gtex_v8','gencodeId':'ENSG00000118271.9','tissueSiteDetailId':t,'itemsPerPage':100000}
 x=get('https://gtexportal.org/api/v2/expression/geneExpression',p)
 (out/f'{t}_expression.json').write_text(json.dumps(x))
 p={'datasetId':'gtex_v8','tissueSiteDetailId':t,'itemsPerPage':100000,'sortBy':'sampleId','sortDirection':'asc'}
 x=get('https://gtexportal.org/api/v2/dataset/sample',p)
 (out/f'{t}_samples.json').write_text(json.dumps(x))
 print(t,len(x['data']))
