import json,pathlib,urllib.request,concurrent.futures
j=json.load(open('/tmp/fig_16924132.json'));root=pathlib.Path('/app/data/raw/depmap21q4_rnai');root.mkdir(parents=True,exist_ok=True)
wanted=['Achilles_gene_effect.csv','sample_info.csv','Achilles_common_essentials.csv','common_essentials.csv','nonessentials.csv','README.txt']
files=[f for f in j['files'] if f['name'] in wanted]
def get(f):
 p=root/f['name']
 if p.exists() and p.stat().st_size==f['size']:print('exists',p,flush=True);return
 tmp=p.with_suffix(p.suffix+'.part')
 with urllib.request.urlopen(f['download_url'],timeout=180) as r,open(tmp,'wb') as w:
  while c:=r.read(1024*1024):w.write(c)
 if tmp.stat().st_size!=f['size']:raise ValueError((tmp.stat().st_size,f['size']))
 tmp.rename(p);print('downloaded',p,p.stat().st_size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(get,files))
