import urllib.request,os,concurrent.futures,zipfile,gzip,time,sys
urls={
 'Gout_GUGC':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST001001-GCST002000/GCST001790/GUGC_MetaAnalysis_Results_Gout.csv.zip?download=1',45683412),
 'urate_WES':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90025001-GCST90026000/GCST90025965/bolt_460K_selfRepWhite.biochemistry_Urate_v2.WES.stats.gz?download=1',244426288),
 'GSE_TPM':('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312908/suppl/GSE312908_RNA_Seq_TPM.txt.gz?download=1',4412644)
}
name=sys.argv[1];url,total=urls[name];dir='/app/data/raw/'+name+'_chunks';os.makedirs(dir,exist_ok=True)
block=2000000
pieces=[(i,min(i+block-1,total-1)) for i in range(0,total,block)]
def retrieve(pair):
 start,end=pair;path=dir+'/%012d.bin'%start+'.gz'
 if os.path.exists(path) and os.path.getsize(path)==end-start+1:return start,'cached'
 for attempt in range(5):
  try:
   q=urllib.request.Request(url,headers={'Range':f'bytes={start}-{end}','Cache-Control':'no-cache'})
   with urllib.request.urlopen(q,timeout=90) as r:
    if r.status!=206 or not (r.headers.get('Content-Range') or '').startswith(f'bytes {start}-{end}/'):raise ValueError(f'unexpected status/range {r.status} {r.headers.get("Content-Range")}')
    data=r.read()
    if len(data)!=end-start+1:raise ValueError(f'short {len(data)} needed {end-start+1}')
   with open(path+'.tmp','wb') as f:f.write(data)
   os.rename(path+'.tmp',path)
   print('ok',start,flush=True);return start,'downloaded'
  except Exception as e:
   print('retry',start,attempt,str(e)[:120],flush=True);time.sleep(.3)
 return start,'FAILED'
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as exe:
 results=list(exe.map(retrieve,pieces))
print('results',results,flush=True)
if all(r[1]!='FAILED' for r in results):
 out='/app/data/raw/'+name+'.verified'
 with open(out,'wb') as f:
  for start,end in pieces:f.write(open(dir+'/%012d.bin'%start+'.gz','rb').read())
 assert os.path.getsize(out)==total
 print('VALIDATED',total,flush=True)
 if name=='Gout_GUGC':
  print('ZIP TEST',zipfile.ZipFile(out).testzip(),flush=True)
  out2='/app/data/raw/GUGC_MetaAnalysis_Results_Gout.csv.zip';os.rename(out,out2)
 else:
  try:
   g=gzip.GzipFile(out);g.read(20);gzip.open(out).read(40);print('GZ MAGIC OK',flush=True)
  except Exception as e:print('GZIP ERROR',e,flush=True)
