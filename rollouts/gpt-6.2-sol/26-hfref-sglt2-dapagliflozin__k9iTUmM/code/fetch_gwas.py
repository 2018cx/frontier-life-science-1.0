import concurrent.futures,requests,json,re,shutil
from pathlib import Path
p=Path('/app/data/raw')
urls={'emd_34705.map.gz':'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-34705/map/emd_34705.map.gz','EMD-34705.json':'https://www.ebi.ac.uk/emdb/api/entry/EMD-34705','validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/he/8hez/8hez_validation.xml.gz','MAGNet.tar':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141910/suppl/GSE141910_RAW.tar','kpmp_tsv.zip':'https://www.proteinatlas.org/download/tsv/rna_single_cell_type_tissue.tsv.zip'}
for x in json.loads((p/'gwasmeta').read_text())['_embedded']['studies']:
 a=x['accessionId'];
 if a in ['GCST90668010','GCST90654628','GCST90726620','GCST90728698','GCST90668011']:
  url=x['summaryStatistics']+'/'
  basename=re.search(fr'href="({a}\.tsv(?:\.gz)?)"',(p/a).read_text()).group(1)
  urls[basename+'-meta.yaml']=url+basename+'-meta.yaml'; urls[basename]=url+basename
for g in ['SLC5A2','SLC5A1','NPPA','PDZK1IP1']:
 for t in ['Kidney_Cortex','Heart_Left_Ventricle','Heart_Atrial_Appendage','Small_Intestine_Terminal_Ileum']:
  from urllib.parse import urlencode
  ens={'SLC5A2':'ENSG00000140675.12','SLC5A1':'ENSG00000100170.9','NPPA':'ENSG00000175206.10','PDZK1IP1':'ENSG00000162366.7'}[g];urls[f'{g}_{t}.json']='https://gtexportal.org/api/v2/expression/geneExpression?'+urlencode({'datasetId':'gtex_v8','gencodeId':ens,'tissueSiteDetailId':t,'itemsPerPage':250})
def fetch(item):
 k,u=item
 try:
  r=requests.get(u,stream=True,timeout=(10,90)); print(k,r.status_code,r.headers.get('Content-Length'),r.headers.get('Content-Range'),flush=True); r.raise_for_status()
  with (p/(k+'.tmp')).open('wb') as f:
   for ch in r.iter_content(1024*1024): f.write(ch)
  (p/(k+'.tmp')).rename(p/k)
  print('done',k,(p/k).stat().st_size,flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(10) as ex:list(ex.map(fetch,[(k,v) for k,v in urls.items() if k.startswith('GCST')]))
