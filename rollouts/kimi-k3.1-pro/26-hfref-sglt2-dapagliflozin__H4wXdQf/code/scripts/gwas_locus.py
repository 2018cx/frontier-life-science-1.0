import requests,zlib,re,time,json
u='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007715/HF_HRC_GWAS_UKBB_EUR.txt.gz'
s=requests.Session()
def fetch(a,b):
 for k in range(4):
  try:
   r=s.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=15);r.raise_for_status()
   try:return zlib.decompressobj(31).decompress(r.content).split(b'\n')
   except Exception as e:
    print('decomp error',a,b,len(r.content),str(e));raise
  except Exception as e:
   print('fetch retry',k,str(e));time.sleep(1)
 raise Exception('fetch')
mid=172272138//2
for step in [2,4,8,16,32,64]:
 for start in range(4000000,172272138-4000000,1000000*step):
  try:
   text=b'\n'.join(fetch(start,start+1000000)).decode('ascii',errors='ignore')
   rows=text.splitlines()[1:-2]
   if rows: print(start,rows[0][:70],rows[-1][:70],flush=True)
  except Exception: pass
 break
