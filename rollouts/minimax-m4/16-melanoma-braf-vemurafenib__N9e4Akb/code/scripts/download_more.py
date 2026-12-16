import sys,os,hashlib,time
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
items=[
('GSE99898_Non-normalized_data.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99898/suppl/GSE99898_Non-normalized_data.txt.gz'),
('GSE99898_RAW.tar','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99898/suppl/GSE99898_RAW.tar'),
('GSE141484_non-normalized_data.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141484/suppl/GSE141484_non-normalized_data.txt.gz'),
]
s=requests.Session()
for name,url in items:
 dest='/app/analysis/data/'+name
 if not os.path.exists(dest):
  for attempt in range(5):
   try:
    with s.get(url,stream=True,timeout=180) as r:
     r.raise_for_status()
     with open(dest+'.part','wb') as f:
      for c in r.iter_content(1<<20): f.write(c)
    os.replace(dest+'.part',dest); break
   except Exception as e:
    print('retry',name,attempt,e,flush=True); time.sleep(3)
 print(name,os.path.getsize(dest),hashlib.sha256(open(dest,'rb').read()).hexdigest(),flush=True)
