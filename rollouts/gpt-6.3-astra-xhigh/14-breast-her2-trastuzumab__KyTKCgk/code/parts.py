import requests,os,json,time,traceback,hashlib
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
files={x['name']:x for x in json.load(open('27993248.json'))['files']}
chunk=5000000
def part(x,j):
 file=Path('raw',x['name']);out=Path('raw',x['name']+'.chunks');start=j*chunk;end=min(x['size'],start+chunk)-1
 if file.exists():return
 for k in range(6):
  try:
   with requests.get(x['download_url'],headers={'Range':f'bytes={start}-{end}'},timeout=60,stream=True) as r:
    assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {start}-{end}/'),r.status_code
    b=r.content;assert len(b)==end-start+1
   with out.open('r+b') as f:f.seek(start);f.write(b)
   return
  except Exception as e:
   if k>2:print(x['name'],j,k,str(e)[:40],flush=True)
   time.sleep(1+k)
 raise ValueError((file,j))
def main():
 jobs=[];done={};total={}
 for name in ['OmicsExpressionProteinCodingGenesTPMLogp1','CRISPRGeneEffect','AvanaRawReadcounts','KYRawReadcounts','OmicsAbsoluteCNGene']:
  n=name+'.csv';x=files[n];p=Path('raw',n+'.part');o=Path('raw',n+'.chunks')
  if Path('raw',n).exists():continue
  i=p.stat().st_size//chunk if p.exists() else 0
  with o.open('wb') as f:
   if i:
    with p.open('rb') as r:f.write(r.read(i*chunk))
  last=(x['size']+chunk-1)//chunk; done[n]=i;total[n]=last
  for j in range(i,last):jobs.append((j/last,x,j))
 with ThreadPoolExecutor(22) as ex:
  task={ex.submit(part,x,j):x for _,x,j in sorted(jobs,key=lambda t:t[0])}
  for fut in as_completed(task):
   x=task[fut];n=x['name'];fut.result();done[n]+=1
   if done[n]%10==0: print(n,done[n],total[n],flush=True)
   if done[n]==total[n]:
    o=Path('raw',n+'.chunks');f=Path('raw',n)
    if f.exists():print(n,'earlier full completed',flush=True);o.unlink();continue
    assert hashlib.file_digest(o.open('rb'),'md5').hexdigest()==x['computed_md5'],n
    o.rename(f);print('verified',n,flush=True)
    with open('sources.tsv','a') as a:print(n,x['download_url'],hashlib.file_digest(f.open('rb'),'sha256').hexdigest(),sep='\t',file=a)
if __name__=='__main__': main()
