import sys,requests
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
u='http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/revised_20210603_V122I.hdx'
r=requests.get(u,headers={'Range':'bytes=0-2000000'},timeout=180); print(r.status_code,len(r.content),r.headers.get('content-range')); open('/app/data/raw/pride/v122i_hdx_head.bin','wb').write(r.content)
print(r.content[:500])
