import sys,os,requests,concurrent.futures
sys.path.insert(0,os.path.dirname(__file__));import dns_http
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292620/suppl/'
files=['GSE292620_H2052_counts.txt.gz','GSE292620_H2452_counts.txt.gz','GSE292620_H28_counts.txt.gz']
jobs=[]
for f in files:
 u=base+f; size=int(requests.head(u,timeout=20).headers['content-length'])
 parts=os.path.join('analysis/data',f+'.parts');os.makedirs(parts,exist_ok=True)
 for st in range(0,size,524288):jobs.append((f,u,st,min(st+524287,size-1),os.path.join(parts,f'{st}.part')))
def one(j):
 f,u,a,b,p=j
 try:
  with requests.get(u,headers={'Range':f'bytes={a}-{b}'},stream=True,timeout=(20,90)) as r:
   r.raise_for_status()
   if r.status_code!=206: raise RuntimeError(f'status {r.status_code}')
   with open(p,'wb') as w:
    for c in r.iter_content(131072):w.write(c)
  if os.path.getsize(p)!=b-a+1:raise RuntimeError(f'size {os.path.getsize(p)}')
  return f,os.path.getsize(p)
 except Exception as e:print('ERR',f,a,repr(e),flush=True);return f,0
with concurrent.futures.ThreadPoolExecutor(12) as ex: out=list(ex.map(one,jobs))
for f in files:
 ps=os.path.join('analysis/data',f+'.parts')
 with open('analysis/data/'+f,'wb') as w:
  for n in sorted(os.listdir(ps),key=lambda x:int(x.split('.')[0])):w.write(open(os.path.join(ps,n),'rb').read())
 print(f,os.path.getsize('analysis/data/'+f))
