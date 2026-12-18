import urllib.request,urllib.error,os,time,zipfile,gzip,shutil,sys
items={
 'gout_GUGC':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST001001-GCST002000/GCST001790/GUGC_MetaAnalysis_Results_Gout.csv.zip?download=1',45683412),
 'urate_WES':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90025001-GCST90026000/GCST90025965/bolt_460K_selfRepWhite.biochemistry_Urate_v2.WES.stats.gz?download=1',244426288),
 'GSE_TPM':('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312908/suppl/GSE312908_RNA_Seq_TPM.txt.gz',4432644),
 '8J79_sf':('https://files.rcsb.org/download/8J79-sf.cif',18243855),
}
which=sys.argv[1] if len(sys.argv)>1 else 'gout_GUGC'
url,total=items[which]
out='/app/data/raw/'+which+'.part';log=open('/app/analysis/logs/range_fetch_'+which+'.txt','a',buffering=1)
f=open(out,'ab' if os.path.exists(out) and os.path.getsize(out)>0 else 'wb+')
pos=f.tell()
f.seek(pos)
print('start bytes',pos,'target',total,flush=True)
for trial in range(6):
 if pos>=total:break
 try:
  req=urllib.request.Request(url,headers={'Range':f'bytes={pos}-'} if pos else {})
  with urllib.request.urlopen(req,timeout=50) as r:
   print('attempt',trial,'status',r.status,'range',r.headers.get('Content-Range'),flush=True)
   if pos and r.status!=206:raise ValueError('range ignored')
   while True:
    chunk=r.read(4096)
    if not chunk:break
    
    if pos+len(chunk)>total:raise ValueError('server sent too many bytes')
    f.write(chunk);pos+=len(chunk)
   f.flush()
 except Exception as e:
  print('STOP',repr(e),'pos',pos,flush=True)
  f.flush()
  time.sleep(1)
f.close()
print('Stopping bytes',pos,'target',total,'fraction',pos/total,flush=True)
