import requests,os,concurrent.futures,time
base='/app/analysis/drg155'; os.makedirs(base,exist_ok=True)
files=[]
for k in range(377,393):
 files.append((f'/geo/samples/GSM4710nnn/GSM471{k:03d}/suppl/GSM471{k:03d}_'+('F1_IN' if k==377 else ''),None))
# derive from filelist known list by fetch
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155676/suppl/filelist.txt'
txt=requests.get(u,timeout=60).text
import re
files=re.findall(r'File\s+(\S+\.txt\.gz)',txt)
print(len(files),files)
def get(fn):
 gsm=fn.split('_')[0]
 # accession mapping: GSM4710377 F1_IN etc in order k=377..392 matching filelist order
 u='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4710nnn/'+gsm+'/suppl/'+fn
 out='/app/analysis/drg155/'+fn
 for j in range(4):
  try:
   r=requests.get(u,timeout=90)
   if r.status_code==200 and len(r.content)>100000:
    open(out,'wb').write(r.content); return fn,len(r.content)
  except Exception as e: pass
  time.sleep(1)
 return fn,'FAIL'
# Need exact GSM per file from series matrix table or list ordering
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for x in ex.map(get,files): print(x,flush=True)
