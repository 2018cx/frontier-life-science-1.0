import requests,concurrent.futures
E='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
U={'plaq_annot':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz','plaq_annot2':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244&targ=self&form=text&view=full','cad0':E+'GCST90132001-GCST90133000/GCST90132314/','cad3':E+'GCST005001-GCST006000/GCST005195/','neur':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv','efg':'https://www.ebi.ac.uk/gwas/api/v2/studies/GCST90132314','finlof':'https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o?prefix=lof/&maxResults=12'}
def f(z):
 k,u=z
 try:
  r=requests.get(u,timeout=15); print(k,r.status_code,len(r.content),flush=True)
  if r.ok:open('data/raw/'+k,'wb').write(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(12) as e:list(e.map(f,U.items()))
