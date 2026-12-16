import requests,concurrent.futures as f,sys,os
os.chdir('/app/analysis')
def get(line):
 n,u=line.strip().split(' ',1)
 try:
  if not os.path.isfile(n):
   with requests.get(u,stream=True,timeout=100) as r:
    if r.status_code!=200: print(n,r.status_code,flush=True);return
    with open(n+'.part','wb') as w:
     for chunk in r.iter_content(1024*256):w.write(chunk)
    os.rename(n+'.part',n)
  print(n,os.stat(n).st_size,open(n,'rb').read(65),flush=True)
 except Exception as e:print(n,e,flush=True)
if __name__=='__main__':
 lines=sys.stdin.readlines();open('sources','a').writelines(lines)
 with f.ThreadPoolExecutor(12) as p:list(p.map(get,lines))
