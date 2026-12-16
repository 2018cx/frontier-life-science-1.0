import concurrent.futures as cf,requests,os,hashlib,json
name='AvanaRawReadcounts.csv';url=dict(l.split() for l in open('urls'))[name];f=next(x for x in json.load(open('fig'))['files'] if x['name']==name);size=f['size'];fd=os.open('tempdata',os.O_RDWR|os.O_CREAT);step=5000000
def run(i):
 end=min(i+step,size)-1
 for j in range(4):
  try:
   r=requests.get(url,headers={'Range':f'bytes={i}-{end}'},timeout=40);assert len(r.content)==end-i+1;os.pwrite(fd,r.content,i);return
  except Exception as e:print(i,str(e)[:50],flush=True)
 raise ValueError(i)
with cf.ThreadPoolExecutor(16) as p:list(p.map(run,range(0,size,step)))
print(hashlib.file_digest(open('tempdata','rb'),'md5').hexdigest(),f['computed_md5']);os.rename('tempdata',name)
