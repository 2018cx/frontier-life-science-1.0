from common import *
sets=json.loads(get('https://api.cellxgene.cziscience.com/curation/v1/datasets','census.json',timeout=120))
def fetch(a):
 obj=next(x for x in a['assets'] if x['filetype']=='H5AD');name=a['dataset_id']+'.h5ad';path=raw/name
 if path.exists() and path.stat().st_size==obj['filesize']:return name
 r=requests.get(obj['url'],stream=True,timeout=120);print(a['title'],r.status_code,r.headers.get('Content-Length'),flush=True);r.raise_for_status();h=hashlib.sha256()
 with open(path,'wb') as out:
  for b in r.iter_content(1048576):out.write(b);h.update(b)
 assert path.stat().st_size==obj['filesize'],path.stat().st_size
 with open(base/'sources.tsv','a') as out: print(name,path.stat().st_size,h.hexdigest(),obj['url'],sep='\t',file=out)
 return name
pool(fetch,[a for a in sets if a['dataset_id'][:6] in ['0d3807','9ba037']])
