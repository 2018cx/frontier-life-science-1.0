exec(open('start.py').read().split('urls=')[0]);import json
for k in ['3400843','3400843/versions/1','11384241','11791698']:
 r=requests.get('https://api.figshare.com/v2/articles/'+k,timeout=12)
 if r.ok:
  print(k,[(x['name'],x['id']) for x in r.json()['files'] if 'rppa' in x['name'].lower() or 'protein' in x['name'].lower()]);
  for x in r.json()['files']:
   if 'rppa' in x['name'].lower():get((x['name'],x['download_url']))
