import sys,requests
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
u='http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/revised_20210603_V122I.hdx'
for n in [10000,100000,1000000]:
 try:
  r=requests.get(u,headers={'Range':f'bytes=0-{n-1}'},timeout=120,stream=True); print(n,r.status_code,r.headers.get('content-range'),r.headers.get('content-length'))
  data=b''.join(r.iter_content(65536)); print('got',len(data));open(f'/app/data/raw/pride/v122i_hdx_head_{n}.bin','wb').write(data)
 except Exception as e: print('err',n,e)
