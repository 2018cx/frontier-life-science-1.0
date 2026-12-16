import requests, concurrent.futures
urls={
'pdbe':'https://www.ebi.ac.uk/pdbe/search/pdb/select?q=molecule_name:transthyretin&fl=pdb_id,title,assembly_id,resolution,experimental_method&rows=300&wt=json',
'pdbe_fibril':'https://www.ebi.ac.uk/pdbe/search/pdb/select?q=title:transthyretin%20AND%20title:fibril&fl=pdb_id,title,resolution,experimental_method&rows=200&wt=json',
'mave':'https://api.mavedb.org/api/v1/score-sets/search',
'fg':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_E4_AMYLOIDOSIS.gz',
'fg2':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_AMYLOIDOSIS.gz',
'fg3':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_E4_AMYLOID.gz',
'fgmanifest':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv',
'opengwas':'https://gwas.mrcieu.ac.uk/datasets/?trait__icontains=amyloidosis',
'pride':'https://www.ebi.ac.uk/pride/ws/archive/v2/projects?keyword=cardiac%20amyloidosis&pageSize=30',
'ebi_gwas':'https://www.ebi.ac.uk/gwas/api/search/downloads/summary_statistics',
}
def run(item):
 name,url=item
 try:
  r=requests.post(url,json={'text':'transthyretin'},timeout=15) if name=='mave' else requests.get(url,timeout=15,stream=name.startswith('fg'))
  if name.startswith('fg'): return name,r.status_code,r.headers.get('Content-Length'), next(r.iter_content(150)) if not r.ok or name=='fgmanifest' else ''
  if name.startswith('pdbe'): return name,r.status_code,[(v.get('pdb_id'),v.get('title'),v.get('resolution')) for v in r.json()['response']['docs']]
  if name=='pride' and r.ok: return name,[(x['accession'],x['title']) for x in r.json()]
  if name=='opengwas':
   from bs4 import BeautifulSoup
   return name,BeautifulSoup(r.text,'html.parser').get_text(' ',strip=True)[-3500:]
  return name,r.status_code,r.text[:400]
 except Exception as e: return name,str(e)
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
 for result in ex.map(run,urls.items()): print(result)
