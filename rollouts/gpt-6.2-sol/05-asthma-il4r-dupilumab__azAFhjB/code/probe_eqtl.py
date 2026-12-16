import requests,concurrent.futures
part='/pub/databases/spot/eQTL/'
urls={}
for host in ['ftp.ebi.ac.uk','ftp.ebi.ac.uk:443','www.ebi.ac.uk','ftp.ebi.ac.uk.']:
 for d,s in [('QTD000271','QTS000015'),('QTD000454','QTS000026')]:
  urls[(host,d,'tbi')]='https://'+host+part+f'sumstats/{s}/{d}/{d}.all.tsv.gz.tbi';urls[(host,d,'pq')]='https://'+host+part+f'r8/sumstats/{s}/{d}/{d}.all.parquet'
def run(i):
 k,u=i
 try:
  r=requests.get(u,headers={'Range':'bytes=0-32767'},timeout=8,stream=True);print(k,r.status_code,r.headers.get('Content-Range'),next(r.iter_content(8)),flush=True)
 except Exception as e: print(k,str(e)[:220],flush=True)
with concurrent.futures.ThreadPoolExecutor(6) as e:list(e.map(run,urls.items()))
