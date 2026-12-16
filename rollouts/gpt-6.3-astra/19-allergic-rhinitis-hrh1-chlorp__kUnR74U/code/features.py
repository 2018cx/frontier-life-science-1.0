from find import *
import urllib.parse as up
d={}
for u in re.findall('ftp://[^ ]+?filtered_features.tsv.gz',open('261706soft').read()):
 f=u.split('/')[-1];k=f.split('_')[0];d['enc'+f]='https://www.ncbi.nlm.nih.gov/geo/download/?acc='+k+'&format=file&file='+f.replace('_','%5F').replace('.','%2E').replace('-','%2D')
def run(k):
 r=requests.get(d[k],stream=True,timeout=40);print(k,r.status_code,r.headers.get('Content-Length'),flush=True)
 if r.ok:
  with open(k+'.partial','wb') as out:
   for buf in r.iter_content(2**16):out.write(buf)
  os.rename(k+'.partial',k);open('sources','a').write(k+' '+d[k]+'\n')
with c.ThreadPoolExecutor(8) as p:list(p.map(run,d))
