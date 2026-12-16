import sys,requests,zlib,time,struct,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Test whether harmonised .gz files are BGZF (if so remote tabix-like decompression is feasible)
for name,u in {
'ldl':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018961/harmonised/GCST90018961.h.tsv.gz',
'cad':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132315/harmonised/GCST90132315.h.tsv.gz',
}.items():
 for i in range(5):
  try:
   r=requests.get(u,headers={'Range':'bytes=0-65535'},timeout=60); break
  except: time.sleep(2)
 d=zlib.decompressobj(16+zlib.MAX_WBITS); t=d.decompress(r.content)
 # Parse first gzip member BSIZE and whether extra BC present
 print(name,r.status_code,len(r.content),'hdr',r.content[:20],'firstdec',len(t),t[:50])
