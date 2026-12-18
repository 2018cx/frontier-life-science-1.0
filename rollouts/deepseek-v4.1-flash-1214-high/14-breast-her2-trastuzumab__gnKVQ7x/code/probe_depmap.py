import requests,re,time
s=requests.Session(); s.headers.update({'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/124.0 Safari/537.36'})
# Try alternative CDN backends for figshare artifacts
for host in ['ndownloader.figshare.com','ndownloader.figshare.com/files','figshare.ndownloader.com']:
 for scheme in ['https']:
  for path in ['/files/51064667','/file/51064667','/51064667']:
   u=f'{scheme}://{host}{path}'
   try:
    r=s.get(u,headers={'Range':'bytes=0-500'},timeout=20,allow_redirects=True)
    print(u,r.status_code,len(r.content),r.url[:100],r.headers.get('content-range'))
   except Exception as e: print(u,type(e).__name__)
# Try S3 style URLs guessed from figshare
for u in ['https://s3-eu-west-1.amazonaws.com/pstorage-wellcome-27993248/51064667','https://figshare.com/ndownloader/files/51064667','https://api.figshare.com/v2/file/download/51064667','https://figshare.com/ndownloader/files/51064667?download=1']:
 try:
  r=s.get(u,headers={'Range':'bytes=0-500'},timeout=20,allow_redirects=True)
  print(u,r.status_code,len(r.content),r.url[:100],r.headers.get('content-range'))
 except Exception as e: print(u,type(e).__name__)
