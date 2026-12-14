import json,pathlib,urllib.request,concurrent.futures
j=json.load(open('/tmp/fig_demeter.json'));root=pathlib.Path('/app/data/raw/demeter2');root.mkdir(parents=True,exist_ok=True)
wanted=['D2_combined_gene_dep_scores.csv','D2_combined_gene_dep_score_SDs.csv','sample_info.csv','README.txt','Hart-neg-controls.csv','Hart-pos-controls.csv']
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
