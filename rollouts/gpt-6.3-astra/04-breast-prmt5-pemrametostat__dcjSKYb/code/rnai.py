import requests
s=0;e=169170790
for i in range(13):
 m=0 if i==0 else (s+e)//2
 r=requests.get('https://api.figshare.com/v2/file/download/16718888',headers={'Range':f'bytes={m}-{min(m+120000,e-1)}'},timeout=45);print(r.status_code,len(r.content));a=r.content.splitlines();print(r.status_code,a[0][:65],a[1][:60],a[-2][:60],flush=True)
 if i==0:head=a[0];continue
 for l in a[1:-1]:
  if b'PRMT5 (' in l[:35]:open('rna.csv','wb').write(head+b'\n'+l);quit()
 if a[1].strip(b'"')<b'PRMT5 ':s=m
 else:e=m+120000
