from pathlib import Path
import requests,json
p=Path('/app/data/raw/finngen');p.mkdir(exist_ok=True,parents=True)
base='https://storage.googleapis.com/finngen-public-data-r12/'
for file in ['summary_stats/finngen_R12_manifest.tsv','summary_stats/finngen_R12_summary_stats_readme.txt']:
 r=requests.get(base+file,timeout=90);print(file,r.status_code,len(r.content));(p/Path(file).name).write_bytes(r.content)
 if r.ok and file.endswith('.tsv'):
  print('\n'.join(l for l in r.text.splitlines() if 'PSOR' in l.upper()))
q='https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o'
r=requests.get(q,params={'prefix':'summary_stats/release/','matchGlob':'*PSOR*','maxResults':1000},timeout=90)
print('object search',r.status_code,r.text[:12000]);(p/'psor_objects.json').write_bytes(r.content)
if r.ok:
 for x in r.json().get('items',[]):
  name=x['name'];url=base+name;rr=requests.get(url,timeout=90,stream=True);print(name,rr.status_code,rr.headers.get('content-length'))
  if rr.ok:
   with (p/name.split('/')[-1]).open('wb') as f:
    for chunk in rr.iter_content(2**20):f.write(chunk)
