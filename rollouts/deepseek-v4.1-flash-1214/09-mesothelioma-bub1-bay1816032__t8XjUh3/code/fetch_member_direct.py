import sys,os,time,zipfile,struct,json,requests
sys.path.insert(0,os.path.dirname(__file__));import dns_http,httpzip
BASE='https://cog.sanger.ac.uk/cmp/download/Project_score_raw_counts.zip';HEAD={'User-Agent':'Mozilla/5.0'}
def get_range(a,b):
 for k in range(8):
  try:
   with requests.get(BASE,headers={**HEAD,'Range':f'bytes={a}-{b}'},stream=True,timeout=(30,180)) as r:
    if r.status_code!=206:raise RuntimeError(f'status {r.status_code}')
    with open('analysis/data/tmp_member.bin','wb') as w:
     for c in r.iter_content(262144):w.write(c)
   if os.path.getsize('analysis/data/tmp_member.bin')==b-a+1:return
   raise RuntimeError(f'size {os.path.getsize("analysis/data/tmp_member.bin")}')
  except Exception as e:
   print('retry',k,repr(e),flush=True);time.sleep(5*(k+1))
 raise RuntimeError('range failed')
def fetch(p,out):
 with zipfile.ZipFile(httpzip.HTTPRange(BASE)) as z: i=z.getinfo(p)
 # Local header is 30 + name + extra; read enough to determine variable-length extras.
 n=0
 for k in range(5):
  try:
   r=requests.get(BASE,headers={**HEAD,'Range':f'bytes={i.header_offset}-{i.header_offset+30+len(i.filename.encode())+256}'},timeout=60)
   if r.status_code==206:n=len(r.content);break
  except Exception as e:print('header retry',e);time.sleep(5)
 b=r.content; assert b[:4]==b'PK\x03\x04'; nl,xl=struct.unpack('<HH',b[26:30]);start=i.header_offset+30+nl+xl
 print('member',p,'offset',start,'compressed',i.compress_size,'full request',flush=True)
 get_range(start,start+i.compress_size-1)
 os.replace('analysis/data/tmp_member.bin',out)
 print(out,os.path.getsize(out),flush=True)
if __name__=='__main__':
 os.makedirs('analysis/data/sanger_h226',exist_ok=True)
 for p in sys.argv[1:]:fetch(p,'analysis/data/sanger_h226/'+os.path.basename(p))
