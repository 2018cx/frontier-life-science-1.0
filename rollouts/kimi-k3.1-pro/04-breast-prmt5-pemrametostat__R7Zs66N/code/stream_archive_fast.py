import requests,pathlib,time,tarfile,json,hashlib,sys
out=pathlib.Path('/app/analysis/geo');out.mkdir(exist_ok=True)
for acc in ['GSE236496','GSE236500']:
 p=out/(acc+'_RAW.tar');pre=acc[:6]+'nnn';url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{acc}/suppl/{acc}_RAW.tar'
 r=requests.get(url,timeout=(20,30),stream=True);r.raise_for_status();expected=int(r.headers.get('Content-length','0'))
 print('BEGIN',acc,p.stat().st_size,'EXPECTED',expected,'KB63speed',flush=True)
 with p.open('r+b') as f:
  f.seek(0,2);r=requests.get(url,headers={'Range':f'bytes={p.stat().st_size}-'},stream=True,timeout=(20,60));r.raise_for_status();print('RESUME',r.status_code,flush=True)
  for c in r.iter_content(2**22):f.write(c)
 print('FINISHED',acc,p.stat().st_size,flush=True)
 with tarfile.open(p) as t:
  mem=[{'name':m.name,'size':m.size} for m in t.getmembers()];print(acc,json.dumps(mem,indent=2),flush=True)
  (out/(acc+'_manifest.json')).write_text(json.dumps(mem,indent=2))
  for mem in mem:
   name=mem['name']
   if name.endswith(('_gene_counts.txt.gz','_exon_counts.txt.gz','_gene_exon_counts.txt.gz')) or ('count' in name and 'gz' in name):
    (out/name).write_bytes(t.extractfile(name).read())
