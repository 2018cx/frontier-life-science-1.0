import requests,gzip,pathlib,time,hashlib
out=pathlib.Path('/app/analysis/geo');out.mkdir(exist_ok=True)
for n in ['236496','236499','236500']:
 acc='GSE'+n;pre='GSE'+n[:3]+'nnn'
 tasks=[('soft',f'https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{acc}/soft/{acc}_family.soft.gz',f'{acc}_family.soft.gz'),('matrix',f'https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{acc}/matrix/{acc}_series_matrix.txt.gz',f'{acc}_series_matrix.txt.gz'),('tar',f'https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{acc}/suppl/{acc}_RAW.tar',f'{acc}_RAW.tar')]
 for kind,url,name in tasks:
  path=out/name
  if path.exists() and path.stat().st_size>3000: print('EXISTING',name,path.stat().st_size);continue
  try:
   with requests.get(url,timeout=120,stream=True) as r:
    print('DOWNLOAD',url,r.status_code,r.headers.get('content-length'),flush=True)
    if not r.ok:print(r.text[:200]);continue
    h=hashlib.md5()
    with path.open('wb') as f:
     for chunk in r.iter_content(1024*1024):f.write(chunk);h.update(chunk)
   print('WROTE',name,path.stat().st_size,'MD5',h.hexdigest(),flush=True)
  except Exception as e:print('ERROR',name,repr(e),flush=True)
  time.sleep(.5)
