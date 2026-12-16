import requests,concurrent.futures,json
from pathlib import Path
p=Path('/app/data/raw')
ids=[21400488,12849842,2432788,34637286,21583369,6834731]
urls={}
for j in ids:
 for a,u in enumerate([f'https://api.figshare.com/v2/articles/{j}',f'https://api.figshare.com/v2/articles/{j}/versions/1',f'https://api.figshare.com/v2/articles/{j}/files',f'https://figshare.com/ndownloader/articles/{j}/versions/1',f'https://ndownloader.figshare.com/articles/{j}/versions/1']):urls[f'{j}_{a}']=u
for j in ['transthyretin tetramer dissociation','transthyretin dissociation rates','wild type transthyretin autopsy','transthyretin V122I','transthyretin subunit exchange']:urls[j]='https://api.figshare.com/v2/articles/search'
def f(it):
 k,u=it
 try:
  r=requests.post(u,json={'search_for':k,'limit':55},timeout=12) if u.endswith('search') else requests.get(u,timeout=12); print(k,r.status_code,len(r.content),r.headers.get('Content-Type'),r.text[:80] if len(r.content)<500 else '');
  if r.status_code==200:
   (p/('dep_'+k.replace(' ','_'))).write_bytes(r.content)
   if 'json' in r.headers.get('Content-Type',''):
    j=r.json(); j=j.get('files',[]) if isinstance(j,dict) else j; print(k,[{f:e.get(f) for f in ('id','name','title','download_url','url_public_html','url')} for e in j if isinstance(e,dict) and (e.get('id') in ids or 'download_url' in e)])
 except Exception as e:print(k,str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as e:list(e.map(f,urls.items()))
