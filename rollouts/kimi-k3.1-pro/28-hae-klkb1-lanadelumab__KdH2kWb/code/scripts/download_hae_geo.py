import requests,re,pathlib,tarfile,gzip,hashlib
p=pathlib.Path('/app/data/GSE270837');s=requests.Session()
for sub in ['suppl/','matrix/','soft/']:
 r=s.get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270837/'+sub,timeout=90)
 print(sub,r.status_code,len(r.content),r.text[:6000]);p.joinpath(sub.rstrip('/')+'_index.html').write_text(r.text)
 if sub=='suppl/':
  for name in re.findall(r'href="([^"]+)"',r.text):
   if name.endswith(('.tar','.gz','.xlsx','.xls','.txt','.RCC','.rcc')):
    u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270837/suppl/'+name
    r=s.get(u,timeout=180);print('file',name,r.status_code,len(r.content));p.joinpath(name).write_bytes(r.content)
f=p/'GSE270837_RAW.tar'
if f.exists():
 tar=tarfile.open(f);print('members',[(x.name,x.size) for x in tar.getmembers()]);tar.extractall(p/'raw')
for x in sorted(p.glob('*')):print(x.name,x.stat().st_size)
