import ftplib, io, re, concurrent.futures, sys
HOST='193.62.193.165'
def fetch(n):
    low=((n-1)//1000)*1000+1
    rng=f'GCST{low:08d}-GCST{low+999:08d}'
    path=f'/pub/databases/gwas/summary_statistics/{rng}/GCST{n:08d}'
    f=None
    try:
      f=ftplib.FTP(HOST,timeout=15); f.login()
      lines=[]; f.retrlines('LIST '+path,lines.append)
      mets=[ln.split()[-1] for ln in lines if ln.split() and 'meta.yaml' in ln.split()[-1]]
      if not mets:
        # README often one line; use harmonised listing
        return n,None
      b=io.BytesIO(); f.retrbinary('RETR '+path+'/'+mets[0],b.write)
      txt=b.getvalue().decode('utf-8','replace')
      desc=re.search(r'trait_description:\n(?:\s+- )(.*)',txt)
      trait=desc.group(1) if desc else '?'
      sample=re.search(r'sample_size:\s*(\d+)',txt)
      authors=re.search(r'author_notes:\n(.*)',txt)
      return n,(trait,sample.group(1) if sample else '?',authors.group(1)[:100] if authors else '?')
    except Exception as e:
      return n,None
    finally:
      if f:
       try:f.quit()
       except:pass
ids=[]
for a,b,st in [(90092000,90094000,25)]:ids=list(range(a,b+1,st))
with concurrent.futures.ThreadPoolExecutor(16) as ex:
 for n,r in ex.map(fetch,ids):
  if r: print(n,*r,sep='\t',flush=True)
