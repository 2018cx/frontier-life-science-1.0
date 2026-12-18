import requests,json,pathlib
out=pathlib.Path('/app/analysis/structure_9mgl');out.mkdir(exist_ok=True)
for suffix in ['.cif','.pdb']:
 r=requests.get('https://files.rcsb.org/download/9MGL'+suffix,timeout=120)
 print(suffix,r.status_code,len(r.content))
 if r.ok:(out/('9MGL'+suffix)).write_bytes(r.content)
urls={'entry':'https://data.rcsb.org/rest/v1/core/entry/9MGL','assembly':'https://data.rcsb.org/rest/v1/core/assembly/9MGL/1','polymer_entity':'https://data.rcsb.org/rest/v1/core/polymer_entity/9MGL/1','nonpolymer_entity':'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/9MGL/2'}
for name,url in urls.items():
 r=requests.get(url,timeout=60);print(name,r.status_code)
 if r.ok:
  (out/(name+'.json')).write_text(r.text)
  print(r.text[:4200])
