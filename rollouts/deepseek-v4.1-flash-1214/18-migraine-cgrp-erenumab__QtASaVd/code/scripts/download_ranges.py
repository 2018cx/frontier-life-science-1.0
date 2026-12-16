import subprocess, concurrent.futures, os, sys, time
url=sys.argv[1]; out=sys.argv[2]; size=int(sys.argv[3]); chunk=int(sys.argv[4])
os.makedirs('/app/analysis/data/ranges',exist_ok=True)
parts=[]
for s in range(0,size,chunk): parts.append((s,min(size-1,s+chunk-1)))
def one(t):
 s,e=t; p=f'/app/analysis/data/ranges/{os.path.basename(out)}.{s}'
 if os.path.exists(p) and os.path.getsize(p)==e-s+1:return t,True
 for k in range(12):
  cmd=['curl','-sS','--connect-timeout','15','--max-time','180','--resolve','ftp.ebi.ac.uk:443:193.62.193.165','-r',f'{s}-{e}',url,'-o',p]
  r=subprocess.run(cmd,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  if r.returncode==0 and os.path.exists(p) and os.path.getsize(p)==e-s+1:return t,True
  time.sleep(.5)
 return t,False
with concurrent.futures.ThreadPoolExecutor(16) as ex:
 for t,ok in ex.map(one,parts):
  if not ok: print('FAIL',t,flush=True)
with open(out,'wb') as g:
 for s,e in parts:
  p=f'/app/analysis/data/ranges/{os.path.basename(out)}.{s}'
  g.write(open(p,'rb').read())
