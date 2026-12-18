import requests,time,concurrent.futures
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207083/suppl/GSE207083_RAW.tar'
def get(i):
 lo=512+i*524288; hi=lo+524287
 r=requests.get(u,headers={'Range':f'bytes={lo}-{hi}'},timeout=60)
 return len(r.content),r.status_code
t=time.time()
with concurrent.futures.ThreadPoolExecutor(32) as ex:
 print(list(ex.map(get,range(32))))
print('seconds',time.time()-t)
