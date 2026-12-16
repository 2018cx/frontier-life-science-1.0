import sys,os,time,requests
sys.path.insert(0,'/app/analysis');import net;net.install()
name=sys.argv[1];outdir=sys.argv[2] if len(sys.argv)>2 else '/app/data/raw/wheels';os.makedirs(outdir,exist_ok=True)
for i in range(8):
 try:
  r=requests.get('https://pypi.org/pypi/'+name+'/json',timeout=60);print(r.status_code,len(r.content));
  if r.status_code==200:break
 except Exception as e:print(e);time.sleep(2)
d=r.json();ver=d['info']['version'];print('version',ver)
files=d['urls']
# choose cp312 manylinux x86_64 wheel, or py3 none
cand=[f for f in files if f['filename'].endswith('.whl') and ('cp312' in f['filename'] or 'py3-none-any' in f['filename']) and ('manylinux' in f['filename'] or 'any' in f['filename']) and ('x86_64' in f['filename'] or 'none-any' in f['filename'])]
print([f['filename'] for f in cand])
if not cand: sys.exit(1)
f=cand[0];u=f['url'];print(u)
for i in range(8):
 try:
  rr=requests.get(u,timeout=180);print(rr.status_code,len(rr.content));
  if rr.status_code==200:
   open(os.path.join(outdir,f['filename']),'wb').write(rr.content);print('saved');break
 except Exception as e:print(e);time.sleep(2)
