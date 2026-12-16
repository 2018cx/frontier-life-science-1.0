import sys;sys.path.insert(0,'/app/analysis');import net
import requests,os,time
net._magic['ftp.ebi.ac.uk']='193.62.193.165';net._magic['www.ebi.ac.uk']='193.62.192.80';net._magic['ftp.ncbi.nlm.nih.gov']='130.14.250.12';net._magic['www.ncbi.nlm.nih.gov']='34.107.134.59'
def fetch_range(url,out,chunk=100000):
 total=None; parts=[]
 while total is None or sum(len(x) for x in parts)<total:
  a=sum(len(x) for x in parts); b=a+chunk-1
  for tries in range(12):
   try:
    r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=(20,45))
    if r.status_code in (200,206) and len(r.content)>0:
     parts.append(r.content)
     cr=r.headers.get('content-range')
     if cr and '/' in cr: total=int(cr.split('/')[-1])
     elif r.status_code==200: total=len(r.content)
     break
   except Exception as e:
    print('retry',os.path.basename(out),a,tries,type(e).__name__,flush=True);time.sleep(1)
  else: raise RuntimeError(f'failed {url} {a}')
  print(os.path.basename(out),sum(len(x) for x in parts),'/',total,flush=True)
 data=b''.join(parts);open(out,'wb').write(data)
if __name__=='__main__':
 fetch_range(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 100000)
