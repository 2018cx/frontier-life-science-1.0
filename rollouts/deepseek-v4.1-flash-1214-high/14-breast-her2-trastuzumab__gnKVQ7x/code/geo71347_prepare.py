import requests,os
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71347/suppl/GSE71347_RAW.tar'
path='/app/data/geo/GSE71347_RAW.tar'
# use resumable ranges to ensure complete 118 MB
total=117964800
with open(path,'wb') as f:
 pos=0
 while pos<total:
  end=min(pos+4*1024*1024-1,total-1)
  for tries in range(10):
   try:
    r=requests.get(u,headers={'Range':f'bytes={pos}-{end}'},timeout=90)
    if r.status_code in (200,206) and len(r.content)==end-pos+1:
     f.write(r.content); pos+=len(r.content); print(pos//(1024*1024),'MB'); break
   except Exception as e: print('retry',tries,type(e).__name__)
  else: print('FAILED at',pos); break
print('done',os.path.getsize(path))
