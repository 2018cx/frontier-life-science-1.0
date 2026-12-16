import gzip,struct,requests
f=gzip.open('finidx');print(f.read(4));i=lambda:struct.unpack('<i',f.read(4))[0];n=i();f.read(24);names=f.read(i()).split(b'\0');print(names)
for k in range(n):
 for j in range(i()):
  binid=i();f.read(i()*16)
 l=[struct.unpack('<Q',f.read(8))[0]>>16 for j in range(i())]
 if names[k]==b'12':
  a,b=l[100],l[200]+65536;print(a,b,flush=True);url='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_HYPTENS.gz';r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},stream=True);print(r.status_code,r.headers.get('Content-Range')); 
  if r.status_code==206:open('local.gz','wb').write(r.content)
