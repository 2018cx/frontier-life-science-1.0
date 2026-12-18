import socket,ssl,gzip,http.client,time,os,sys
host='ftp.ebi.ac.uk'
base='/pub/databases/gwas/summary_statistics/GCST90025001-GCST90026000/GCST90025965/bolt_460K_selfRepWhite.biochemistry_Urate_v2.WES.stats.gz'
url=base+'?download=1'
class TimeoutReader:
 def __init__(self,response):self.i=0;self.r=response;self.length=int(response.headers.get('Content-Length','0'));self.data=response.read()
 def read(self,n=-1):
  if n<0:n=self.length-self.i
  x=self.data[self.i:self.i+n];self.i+=len(x)
  # Reconnect at nominal end to prevent source termination from being hidden.
  if self.i>=self.length and self.r.will_close:
   return x
  if not x:
   raise http.client.IncompleteRead(b'',self.length)
  return x
 def close(self):pass
for attempt in range(3):
 try:
  opener=[]
  c=http.client.HTTPSConnection(host,timeout=50)
  c.request('GET',url,headers={'Accept-Encoding':'identity','Connection':'close'})
  r=c.response
  print('status',r.status,'Content-Length',r.headers['Content-Length'],'Accept-Ranges',r.headers.get('Accept-Ranges'),flush=True)
  source=TimeoutReader(r)
  f=gzip.GzipFile(fileobj=source)
  header=f.readline();out=gzip.open('/app/analysis/tables/urate_WES_XDH.tsv.gz','wt');out.write(header.decode())
  selected=0;n=0;scanChr=None
  for line in f:
   n+=1
   fields=line.split(b'\t')
   if fields[1]==b'2' and int(fields[2])>=31057187 and int(fields[2])<=32137581:
    out.write(line.decode());selected+=1
   if n%1000000==0:print('lines',n,'current',fields[1:3],flush=True)
  print('COMPLETE n',n,'selected',selected,flush=True);out.close();sys.exit(0)
 except Exception as e:
  print('FAILED',attempt,type(e).__name__,str(e),'lines',locals().get('n'),'bytes before decompress fail',source.i if 'source' in locals() else None,flush=True)
  time.sleep(1)
sys.exit(1)
