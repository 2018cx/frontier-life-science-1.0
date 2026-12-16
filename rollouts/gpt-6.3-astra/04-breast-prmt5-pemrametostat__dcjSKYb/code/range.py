import requests,concurrent.futures as cf,json
files=json.load(open('fig'))['files']
def run(x):
 try:
  r=requests.get(x['download_url'],headers={'Range':'bytes=0-999999'},timeout=180,stream=True);print(x['name'],r.status_code,r.headers.get('content-range'),r.headers.get('content-length'),flush=True)
  if r.ok:
   with open('part'+str(x['id']),'wb') as f:
    for part in r.iter_content(1000000):f.write(part)
 except Exception as e:print(str(e)[:80])
with cf.ThreadPoolExecutor(7) as ex:list(ex.map(run,[x for x in files if x['id'] in (46489063,46490878,46500376,46489771,46488025,46486231)]))
