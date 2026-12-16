import sys,os,time,requests
sys.path.insert(0,'/app/analysis');import net;net.install()
url=sys.argv[1];out=sys.argv[2]
for i in range(8):
 try:
  with requests.get(url,stream=True,timeout=120) as r:
   print('status',r.status_code,'len',r.headers.get('content-length'),url)
   if r.status_code!=200: time.sleep(3);continue
   with open(out,'wb') as f:
    for c in r.iter_content(1024*1024): f.write(c)
  print('wrote',os.path.getsize(out));break
 except Exception as e:print('retry',repr(e));time.sleep(3)
