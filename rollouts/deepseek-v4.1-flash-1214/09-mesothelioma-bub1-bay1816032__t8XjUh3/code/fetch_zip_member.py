import sys,os,time,zipfile,struct,requests,zlib
sys.path.insert(0,os.path.dirname(__file__));import dns_http,httpzip
url,member,out=sys.argv[1:]
with zipfile.ZipFile(httpzip.HTTPRange(url)) as z:i=z.getinfo(member)
hdr=requests.get(url,headers={'Range':f'bytes={i.header_offset}-{i.header_offset+30+len(i.filename.encode())+256}'},timeout=60);assert hdr.status_code==206
nl,xl=struct.unpack('<HH',hdr.content[26:30]);start=i.header_offset+30+nl+xl;end=start+i.compress_size-1
for k in range(8):
 try:
  with requests.get(url,headers={'User-Agent':'Mozilla/5.0','Range':f'bytes={start}-{end}'},stream=True,timeout=(30,300)) as r:
   assert r.status_code==206
   raw='analysis/data/fetch_tmp.dat'
   with open(raw,'wb') as w:
    for c in r.iter_content(262144):w.write(c)
  assert os.path.getsize(raw)==i.compress_size
  data=zlib.decompress(open(raw,'rb').read(),-15) if i.compress_type==8 else open(raw,'rb').read()
  open(out,'wb').write(data);print(out,len(data));break
 except Exception as e:print('retry',repr(e),flush=True);time.sleep(5*(k+1))
else:raise SystemExit(1)
