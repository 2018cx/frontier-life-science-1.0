from pathlib import Path
import concurrent.futures, subprocess, gzip, hashlib, json, time, random
root=Path('/app/data/singlecell')
names=['C1','C2','C3']+[f'OA{i}-{j}' for i in range(1,9) for j in range(1,3)]
def check(p):
 try:
  with gzip.open(p) as f:
   while f.read(1024*1024):pass
  return True
 except:return False
def one(i):
 name,size=names[i],None
 gsm=8072834+i
 p=root/name/f'{name}_matrix.mtx.gz'
 if check(p):return {'name':name,'ok':True}
 candidates=[
 f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8072nnn/GSM{gsm}/suppl/GSM{gsm}_{name}_matrix.mtx.gz',
 f'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSM{gsm}&format=file&file=GSM{gsm}%5F{name}%5Fmatrix%2Emtx%2Egz',
 f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255460/suppl/GSE255460_RAW.tar'
 ]
 url=candidates[time.time_ns()%2]
 tmp=p.with_suffix('.tmp.gz')
 print('START',name,url,flush=True)
 cmd=['curl','-4','--silent','--show-error','--fail','-L','--connect-timeout','10','--speed-time','30','--speed-limit','10000','--max-time','360','--retry','1','-o',str(tmp),url]
 result=subprocess.run(cmd,capture_output=True,text=True)
 print("END",name,result.returncode,result.stderr[-400:],flush=True)
 ok=result.returncode==0 and check(tmp)
 if ok:
  tmp.rename(p)
  (root/name/"matrix_verified.txt").write_text("gzip passed\n")
 return {'name':name,'ok':ok,'bytes':p.stat().st_size if p.exists() else 0,'stderr':result.stderr[-400:]}
for round in range(8):
 with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
  for result in ex.map(one,range(len(names))):
   print(result,flush=True)
   if result['ok']:(root/result['name']/'matrix_verified.txt').write_text('gzip passed\n')
 missing=[n for n in names if not check(root/n/f'{n}_matrix.mtx.gz')]
 if not missing:break
 print('Round missing',round,missing,flush=True)
 time.sleep(10)
