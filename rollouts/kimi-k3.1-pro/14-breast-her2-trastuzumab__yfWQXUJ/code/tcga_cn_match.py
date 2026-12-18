import requests,json,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ids=[h['file_id'] for h in json.load(open('/app/data/tcga/expression_file_index.json')) if h['data_format']=='TSV' and any(s.get('sample_type') in ['Primary Tumor','Solid Tissue Normal'] for s in h['cases'][0]['samples'])]
filters={'op':'and','content':[{'op':'in','content':{'field':'file_id','value':ids}}]}
r=requests.get('https://api.gdc.cancer.gov/files',params={'filters':json.dumps(filters),'size':'1500','expand':'cases,cases.samples,cases.samples.portions,cases.samples.portions.analytes,cases.samples.portions.analytes.aliquots'},timeout=60)
print('RNArecords',r.status_code,len(r.content),flush=True);r.raise_for_status();hits=r.json()['data']['hits'];print('hits',len(hits),'first',json.dumps(hits[0],indent=2)[:10000],flush=True)
Path('/app/analysis/rna_aliquot_metadata.json').write_text(json.dumps(hits))
