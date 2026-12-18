import urllib.request,os,time,zipfile,gzip,json,csv
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST001001-GCST002000/GCST001790/GUGC_MetaAnalysis_Results_Gout.csv.zip?download=1'
out='/app/data/raw/Gout_GUGC_fetch.UTFtotal.gz'
used=0
if os.path.exists(out):
 used=os.path.getsize(out)
for attempt in range(7):
 try:
  print('attempt',attempt,'used',used,flush=True)
  req=urllib.request.Request(url,headers={'Range':f'bytes={used}-'} if used else {})
  with urllib.request.urlopen(req,timeout=30) as r:
   print('response',r.status,r.headers.get('Content-Range'),r.headers.get('Content-Length'),flush=True)
   if used and r.status!=206:raise ValueError('Server ignored range')
   with open(out,'ab' if used else 'wb') as f:
    # Data descriptor BLAKE? total obtained from HEAD is authoritative.
    while True:
     data=r.read(16384)
     if not data:break
     if used+len(data)>45683412:raise ValueError('stream overrun')
     used+=len(data);f.write(data);f.flush()
  if used==45683412:break
 except Exception as e:
  print('error',type(e).__name__,str(e),'used',used,flush=True)
  time.sleep(1)
print('finished',used,flush=True)
if used==45683412:
 z=zipfile.ZipFile(out);print(z.namelist(),z.testzip(),flush=True)
 os.rename(out,'/app/data/raw/GUGC_MetaAnalysis_Results_Gout.csv.zip')
