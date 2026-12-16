exec(open('fetch.py').read().split('with cf.ThreadPoolExecutor')[0].replace("x['download_url']","'https://api.figshare.com/v2/file/download/'+str(x['id'])"))
x=next(x for x in files if x['id']==46489063);f=open(x['name']+'.tmp','rb');ids=[i for i in range(0,x['size'],step) if f.seek(i) and f.read(1) in [b'',b'\0']];print(ids,flush=True)
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(run,[(x,i) for i in ids]))
