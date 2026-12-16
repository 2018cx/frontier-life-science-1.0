import sys,requests,os,time
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
os.makedirs('/app/data/raw/pride/PXD027961',exist_ok=True)
for fn in ['TMT_WTTA.pdResultView','TMT_WTTA.msfView','plasma_technical_triplicate.pdResultView']:
 u='http://ftp.pride.ebi.ac.uk/pride/data/archive/2022/12/PXD027961/'+fn;out='/app/data/raw/pride/PXD027961/'+fn
 for a in range(6):
  try:
   r=requests.get(u,timeout=300);print(fn,a,r.status_code,len(r.content),r.headers.get('content-type'))
   if r.status_code==200:open(out,'wb').write(r.content);break
  except Exception as e:print('err',e)
  time.sleep(5)
