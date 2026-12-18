import requests,os,json
base='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205768&targ=self&form=text&view=full'
r=requests.get(base,timeout=60); print(r.status_code,len(r.text)); open('/app/data/GSE205768.soft','w').write(r.text)
for l in r.text.splitlines():
 if l.startswith(('!Series_title','!Series_summary','!Series_overall_design','!Series_supplementary_file')): print(l[:700])
# download raw tar in streaming chunks
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205768/suppl/GSE205768_RAW.tar'
path='/app/data/geo/GSE205768_RAW.tar'
if not os.path.exists(path):
 with requests.get(u,stream=True,timeout=120) as rr:
  rr.raise_for_status(); tot=0
  with open(path,'wb') as f:
   for ch in rr.iter_content(1024*1024):
    f.write(ch); tot+=len(ch)
    if tot//(10*1024*1024)!=(tot-len(ch))//(10*1024*1024): print('MB',tot//(1024*1024))
print('size',os.path.getsize(path))
