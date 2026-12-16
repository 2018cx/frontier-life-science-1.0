from ranges import *
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import zlib,gzip,hashlib
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006862/harmonised/29273806-GCST006862-EFO_0000270.h.tsv.gz'
raw=Path('/app/data/raw');step=1048576
start,n=fetch_range(u,0,step-1); print('TAGC compressed bytes',n,flush=True)
def run(i):return fetch_range(u,i,min(i+step-1,n-1),retries=8)[0]
with open(raw/'TAGC.full.tsv.gz','wb') as w,ThreadPoolExecutor(8) as e:
 w.write(start)
 for i,x in enumerate(e.map(run,range(step,n,step))):
  w.write(x)
  if i%10==9:print('tagc compressed downloaded MiB',i+2,flush=True);w.flush()
assert hashlib.md5((raw/'TAGC.full.tsv.gz').read_bytes()).hexdigest()=='867ee7298d22227a309a9684fdc69ad0'
with gzip.open(raw/'TAGC.full.tsv.gz','rt') as f,gzip.open(raw/'TAGC.locus.tsv.gz','wt') as g:
 g.write(next(f)); n=0
 for row in f:
  a=row.split('\t',4)
  if a[2]=='16' and 26313462<=int(a[3])<=28365558:g.write(row);n+=1
 print('TAGC locus total',n,flush=True)
