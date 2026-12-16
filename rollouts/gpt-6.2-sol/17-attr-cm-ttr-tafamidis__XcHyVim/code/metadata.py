import requests,concurrent.futures,json
roots={'pdb':'https://www.ebi.ac.uk/pdbe/search/pdb/select','gwas':'https://www.ebi.ac.uk/gwas/api/search/downloads/summary_statistics','dryad':'https://datadryad.org/api/v2/search','zenodo':'https://zenodo.org/api/records','pride':'https://www.ebi.ac.uk/pride/ws/archive/v3/search/projects','ebi':'https://www.ebi.ac.uk/ebisearch/ws/rest/pride','massive':'https://massive.ucsd.edu/ProteoSAFe/MassiveServlet','figshare':'https://api.figshare.com/v2/articles/search'}
rs=json.load(open('/app/data/raw/search_transthyretin_amyloid_fibril.json'))['result_set']; ds=json.load(open('/app/data/raw/search_tafamidis.json'))['result_set']; ids=sorted({r['identifier'].lower() for r in rs+ds}|set('1tta 1ttr 1ttr 1ttb 1ttc 5ttr 3cb r'.split()))
queries=[('pdb',{'q':'pdb_id:('+ ' '.join(ids)+')','fl':'pdb_id,title,resolution,experimental_method,emdb_accession,release_year','rows':300,'wt':'json'}),('pdb',{'q':'title:(tafamidis OR v122i OR v30m OR t119m) AND transthyretin','fl':'pdb_id,title,resolution,experimental_method','rows':150,'wt':'json'})]
for term in ('transthyretin','tafamidis'):
 queries += [(k,({'q':term,'per_page':50} if k=='dryad' else {'q':term,'size':40} if k=='zenodo' else {'query':term,'size':40,'format':'json'} if k=='ebi' else {'keyword':term,'pageSize':25} if k=='pride' else {'search_for':term,'limit':40})) for k in ('dryad','zenodo','ebi','pride','figshare')]
def run(tp):
 i,(k,p)=tp
 try:
  r=requests.post(roots[k],json=p,timeout=20) if k=='figshare' else requests.get(roots[k],params=p,timeout=20); print(i,k,r.status_code,len(r.content),r.text[:100] if not r.ok else '')
  if not r.ok:return
  j=r.json(); open(f'/app/data/raw/meta{i}.json','w').write(r.text)
  if k=='pdb': print('\n'.join(str(d) for d in j['response']['docs'] if i or any(w in d['title'].lower() for w in ['tafamidis','ex vivo','cryo','cardiac','myocard','heart','tissue','v122i','v30m','t119m','amyloid fibril'])))
  if k=='dryad': print(i,[(x.get('identifier'),x.get('title')) for x in j['_embedded']['stash:datasets']]);
  if k=='zenodo': print(i,[(x.get('id'),x['metadata'].get('title'),[f['key'] for f in x.get('files',[])]) for x in j['hits']['hits']]);
  if k=='figshare': print(i,[(v['id'],v['title']) for v in j]);
  if k=='ebi':print(i,[(d.get('id'),d.get('fields')) for d in j['entries']][:30])
  if k=='pride':print(i,str(j)[:500]);
 except Exception as e:print(i,k,e)
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as e: list(e.map(run,enumerate(queries)))
