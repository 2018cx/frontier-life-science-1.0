import json,pathlib,urllib.request,concurrent.futures
j=json.load(open('/app/data/raw/figshare_prism19q4.json'));root=pathlib.Path('/app/data/raw/prism19q4');root.mkdir(parents=True,exist_ok=True)
wanted=['primary-screen-readme.txt','secondary-screen-readme.txt','primary-screen-replicate-collapsed-treatment-info.csv','secondary-screen-replicate-collapsed-treatment-info.csv','primary-screen-cell-line-info.csv','secondary-screen-cell-line-info.csv']
files=[f for f in j['files'] if f['name'] in wanted]
def get(f):
 p=root/f['name']
 if not p.exists():
  with urllib.request.urlopen(f['download_url'],timeout=180) as r,open(p,'wb') as w:
   while c:=r.read(1024*1024):w.write(c)
 print(p,p.stat().st_size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(get,files))
