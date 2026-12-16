from pathlib import Path
import requests,concurrent.futures as ex, subprocess as sp, pandas as pd
r=Path('/app/data/raw/PXD029116');r.mkdir(exist_ok=True)
b='https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/05/PXD029116/'; j=requests.get('https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD029116/files',params={'pageSize':100},timeout=15).json();
fs={p['fileName']:p['fileSizeBytes'] for p in j if p['fileName'].endswith('.mzid.gz')};print('expected files',len(fs),sum(fs.values()),flush=True)
def get(f):
 n,sz=f;p=r/n
 if p.exists() and p.stat().st_size==sz:return
 for host in [b,b.replace('ftp.pride.ebi.ac.uk','ftp.ebi.ac.uk'),b+'']:
  a=sp.run(['curl','-fsSL','--max-time','65',host+n,'-o',str(p)],capture_output=True)
  if a.returncode==0 and p.stat().st_size==sz:print(n,'ok',flush=True);return
 print(n,'failed',flush=True)
with ex.ThreadPoolExecutor(16) as e:list(e.map(get,fs.items()))
