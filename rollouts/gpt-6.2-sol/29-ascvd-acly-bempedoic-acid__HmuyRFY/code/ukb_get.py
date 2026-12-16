import requests,concurrent.futures
base='https://pheweb.org/UKB-SAIGE/'; code='411.4'
U={k:base+v for k,v in {'reg1':f'api/region/{code}/17:39900000-40200000','reg2':f'api/region/{code}/lz-results/?filter=chromosome%20eq%20%2717%27%20and%20position%20ge%2039900000%20and%20position%20le%2040200000','reg3':f'api/region/{code}/lz-results/?filter=chromosome%20eq%2017%20and%20position%20ge%2039900000%20and%20position%20le%2040200000','reg4':f'region/{code}/17:39900000-40200000','ukbvard':f'api/variant/17-40065486-C-A','reg5':f'pheno/{code}','UKB_range':f'download/{code}'}.items()}
def f(z):
 k,u=z
 try:
  headers={'Range':'bytes=0-4095'} if k=='UKB_range' else {};r=requests.get(u,headers=headers,timeout=10,stream=True); print(k,r.status_code,r.headers.get('content-length'),r.headers.get('content-range'),r.headers.get('content-type'),flush=True)
  if r.ok:
   if k=='UKB_range': dat=next(r.iter_content(4096))
   else:dat=r.content
   open('data/raw/'+k,'wb').write(dat)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(10) as ex:list(ex.map(f,U.items()))
