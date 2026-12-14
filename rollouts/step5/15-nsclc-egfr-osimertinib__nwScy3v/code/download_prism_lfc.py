import json,pathlib,urllib.request
j=json.load(open('/app/data/raw/figshare_repurposing24q2.json'))
f=next(f for f in j['files'] if f['name']=='Repurposing_Public_24Q2_LFC.csv')
p=pathlib.Path('/app/data/raw/prism24q2')/f['name'];tmp=p.with_suffix('.csv.part')
if not p.exists():
 with urllib.request.urlopen(f['download_url'],timeout=180) as r,open(tmp,'wb') as w:
  while c:=r.read(1024*1024):w.write(c)
 if tmp.stat().st_size!=f['size']:raise ValueError((tmp.stat().st_size,f['size']))
 tmp.rename(p)
print(p,p.stat().st_size)
