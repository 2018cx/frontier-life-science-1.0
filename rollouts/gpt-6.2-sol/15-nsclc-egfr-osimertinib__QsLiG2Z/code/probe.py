import requests as r,concurrent.futures as c,time
urls=[('down',f'https://ndownloader.figshare.com/files/{i}',i) for i in (51064667,51064880,51065741,51063578,51064568)] + [('api',f'https://api.figshare.com/v2/file/download/{i}',i) for i in (51064667,51064880,51065741,51063578,51064568)]+ [('hms','https://lincs.hms.harvard.edu/_static/db/prod-20200624/kinomescan.html',0)]+[('rcsb',f'https://files.rcsb.org/download/{i}.cif',i) for i in ['7JXW','7K1H','6JXT','7JXM','7JXP','6JWL']]
def f(item):
 t,u,i=item; start=time.monotonic()
 try:
  with r.get(u,headers={'Range':'bytes=1048576-2097151'} if t in ['down','api'] else {},timeout=(8,12),stream=True) as s:
   if t not in ['down','api'] and s.ok:open('data/raw/'+(str(i)+'.cif' if t=='rcsb' else 'hms_kinome.html'),'wb').write(s.content)
   else: n=len(next(s.iter_content(1024*1024)))
   print(t,i,s.status_code,s.headers.get('content-range'),round(time.monotonic()-start,2),s.url.split('?')[0],flush=True)
 except Exception as e: print(t,i,str(e),flush=True)
with c.ThreadPoolExecutor() as e:list(e.map(f,urls))
