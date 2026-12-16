import requests,concurrent.futures,json
from pathlib import Path
p=Path('/app/data/raw'); base='https://www.ebi.ac.uk'
urls={'gwas_entries':base+'/gwas/rest/api/studies/search/findByDiseaseTrait?diseaseTrait=transthyretin%20amyloidosis','gwas_efo':base+'/ols4/api/search?q=transthyretin%20amyloid%20cardiomyopathy&exact=false&rows=12','pride_cardiac':base+'/ebisearch/ws/rest/pride?query=%22cardiac%20amyloidosis%22&size=30&format=json&fields=name,description','pride_attr':base+'/ebisearch/ws/rest/pride?query=%22transthyretin%20amyloidosis%22&size=30&format=json&fields=name','fgorgan':'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_E4_AMYL_ORGAN.gz.tbi','fgunspec':'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_E4_AMYLNAS.gz.tbi','fgsecondary':'https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_E4_AMYL_SCNDSYST.gz.tbi','pan_idx':'https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files_tabix/icd10-E85-both_sexes.tsv.bgz.tbi','allofus':'https://allofus.nih.gov/' }
for a in '3tct 4his 6e6z 1tta 1ttr 4pwe 6e72 6fft'.split():
 urls[a+'-assembly']=f'https://files.rcsb.org/download/{a.upper()}-assembly'+('2' if a=='1ttr' else '1')+'.cif.gz'
 if a in ['3tct','4his','6e6z','1tta']:
  urls[a+'-val']=f'https://files.rcsb.org/pub/pdb/validation_reports/{a[1:3]}/{a}/{a}_validation.xml.gz'
  urls[a+'-sf']=f'https://files.rcsb.org/download/{a.upper()}-sf.cif'
for a in '8ade 8e7d 8e7h 8e7i 8e7j 8pkg 9bdm'.split():
 urls[a+'-val']=f'https://files.rcsb.org/pub/pdb/validation_reports/{a[1:3]}/{a}/{a}_validation.xml.gz'
def f(item):
 k,v=item
 try:
  r=requests.get(v,timeout=30);print(k,r.status_code,len(r.content));
  if r.ok:(p/k).write_bytes(r.content)
  if k.startswith('pride_'):print(k,[(x['id'],x.get('fields',{}).get('name')) for x in r.json()['entries']])
  if k=='gwas_efo':print(k,[(x['short_form'],x['label']) for x in r.json()['response']['docs']])
  if k=='gwas_entries' and r.ok: print(k,[x.get('accessionId') for x in r.json()['_embedded']['studies']])
 except Exception as e:print(k,e)
with concurrent.futures.ThreadPoolExecutor(max_workers=14) as e:list(e.map(f,urls.items()))
