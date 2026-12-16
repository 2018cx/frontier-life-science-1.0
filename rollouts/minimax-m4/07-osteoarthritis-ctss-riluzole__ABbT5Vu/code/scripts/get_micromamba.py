import dns_patch,requests,os,tarfile,io
u='https://micro.mamba.pm/api/micromamba/linux-aarch64/latest'
r=requests.get(u,timeout=120); print(r.status_code,len(r.content),r.url)
open('/app/analysis/micromamba.tar.bz2','wb').write(r.content)
with tarfile.open(fileobj=io.BytesIO(r.content),mode='r:bz2') as t:
    m=t.getmember('bin/micromamba'); m.extract('/app/analysis')
os.chmod('/app/analysis/bin/micromamba',0o755)
