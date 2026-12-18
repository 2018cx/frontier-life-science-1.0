import requests,pathlib,tarfile,time,hashlib,json
out=pathlib.Path('/app/analysis/geo')
for n in ['236499','236500']:
 acc='GSE'+n;pre='GSE'+n[:3]+'nnn'
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{acc}/suppl/{acc}_RAW.tar';p=out/(acc+'_RAW.tar')
 try:
  with requests.get(url,stream=True,timeout=(15,60)) as r:
   r.raise_for_status();print('DOWNLOAD',acc,r.headers.get('Content-Length'),flush=True)
   with p.open('wb') as f:
    for z in r.iter_content(4*1024*1024):f.write(z)
  print('SAVED',str(p),p.stat().st_size,flush=True)
  with tarfile.open(p) as t:
   mem=[{'name':m.name,'size':m.size} for m in t.getmembers()]
   print('MANIFEST',acc,json.dumps(mem,indent=2),flush=True)
   (out/(acc+'_manifest.json')).write_text(json.dumps(mem,indent=2))
   for m in t.getmembers():
    if m.size<5e7:
     (out/m.name).write_bytes(t.extractfile(m).read())
 except Exception as e:print('ERROR',acc,repr(e),flush=True)
