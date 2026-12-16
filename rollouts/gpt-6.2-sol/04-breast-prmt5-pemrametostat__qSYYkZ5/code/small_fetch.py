from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests,sys,re,time
D=Path('/app/data/raw'); targets={
 'refseqLink.gz':('https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqLink.txt.gz',12902516),
 'proteomics.xlsx':('http://ftp.ebi.ac.uk/pride/data/archive/2025/12/PXD028138/PRMT5_Data_01_-_Proteome_Discoverer_Output.xlsx',10915128),
 'pulldown.txt':('http://ftp.ebi.ac.uk/pride/data/archive/2025/12/PXD028138/proteinGroups_resubmission.txt',3755672),
 }
def getpart(z):
 k,url,lo,hi,tot=z
 for host in [url,url.replace('ftp.ebi.ac.uk','ftp.pride.ebi.ac.uk'),url+'?download=1',url+'?raw=true']*2:
  try:
   r=requests.get(host,headers={'Range':f'bytes={lo}-{hi}'},timeout=(6,18)); cr=r.headers.get('Content-Range','');
   if r.status_code==206 and cr==f'bytes {lo}-{hi}/{tot}' and len(r.content)==hi-lo+1:return lo,r.content
   if r.status_code==200 and len(r.content)==tot:return lo,r.content[lo:hi+1]
   print('retry',k,lo,r.status_code,len(r.content),cr,flush=True)
  except Exception as e: pass
 raise IOError((k,lo))
def run(k):
 url,tot=targets[k]; step=512<<10
 with ThreadPoolExecutor(15) as e: vals=list(e.map(getpart,[(k,url,lo,min(lo+step,tot)-1,tot) for lo in range(0,tot,step)]));
 p=D/(k+'.fresh');p.write_bytes(b''.join(v[1] for v in sorted(vals))); print('DONE',p,p.stat().st_size,flush=True)
with ThreadPoolExecutor() as e:list(e.map(run,sys.argv[1:] or targets))
