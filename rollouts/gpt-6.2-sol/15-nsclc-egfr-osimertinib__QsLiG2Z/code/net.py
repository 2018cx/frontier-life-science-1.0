import requests as r,concurrent.futures as c,time
j={
 'depmapgithub':'https://raw.githubusercontent.com/UCLouvain-CBIO/depmap/master/inst/extdata/metadata.csv',
 'depmaprd':'https://raw.githubusercontent.com/UCLouvain-CBIO/depmap/master/R/depmap.R',
 'depmapupdates':'https://raw.githubusercontent.com/UCLouvain-CBIO/depmap/master/inst/scripts/make-data.R',
 'eh':'https://experimenthub.bioconductor.org/metadata/experimenthub.sqlite3',
 'ehs3':'https://experimenthub.s3.amazonaws.com/metadata/experimenthub.sqlite3',
 'pilot':'https://api.figshare.com/v2/file/download/51065741',
 'omics':'https://storage.googleapis.com/depmap-external-downloads/24q4/OmicsSomaticMutationsMAFProfile.maf',
 'bucket':'https://storage.googleapis.com/storage/v1/b/depmap-external-downloads/o?maxResults=10',
 'broad':'https://depmap.org/portal/api/download/files?release=DepMap%20Public%2024Q4',
 'fullapi':'https://api.figshare.com/v2/file/download/51064667',
 'mafrange':'https://ndownloader.figshare.com/files/51065741?abc=5',
 'oldrel':'https://api.figshare.com/v2/articles/11791698',
 'oldrel2':'https://api.figshare.com/v2/articles/24667905',
}
def f(q):
 k,u=q;ts=time.monotonic()
 try:
  with r.get(u,timeout=(8,24),stream=True,headers={'Range':'bytes=30000000-30010000'} if k=='mafrange' else {},allow_redirects=k!='pilot') as s:
   if k=='pilot':print(k,s.status_code,s.headers.get('location','').split('?')[0],s.headers.keys(),flush=True);return
   if s.ok:
    with open('data/raw/net_'+k,'wb') as o:
     for i,b in enumerate(s.iter_content(65536)):
      o.write(b)
      if i>=31 and k not in ('eh','ehs3'):break
   print(k,s.status_code,s.headers.get('content-length'),time.monotonic()-ts,flush=True)
 except Exception as e:print(k,repr(e),flush=True)
with c.ThreadPoolExecutor() as e:list(e.map(f,j.items()))
