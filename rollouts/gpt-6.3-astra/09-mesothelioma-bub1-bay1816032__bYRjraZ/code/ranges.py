import requests,concurrent.futures as cf,os,json,hashlib,time
os.makedirs('parts',exist_ok=True)
def block(args):
 id,start,end=args;path=f'parts/{id}_{start}_{end}'
 if os.path.exists(path):return open(path,'rb').read()
 for i in range(4):
  try:
   r=requests.get('https://ndownloader.figshare.com/files/'+str(id),headers={'Range':f'bytes={start}-{end-1}'},timeout=45);assert len(r.content)==end-start;open(path,'wb').write(r.content);return r.content
  except Exception as e:print(start,type(e),flush=True)
 raise ValueError(path)
if __name__=='__main__':
 f=next(f for f in json.load(open('fig'))['files'] if f['id']==51064667);n=f['size'];step=1000000
 with cf.ThreadPoolExecutor(24) as pool,open('effect','wb') as out:
  for b in pool.map(block,[(f['id'],i,min(n,i+step)) for i in range(0,n,step)]):out.write(b)
 assert hashlib.md5(open('effect','rb').read()).hexdigest()==f['computed_md5'];print('verified')
