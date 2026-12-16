import sys,os,time,requests,concurrent.futures
sys.path.insert(0,os.path.dirname(__file__));import dns_http
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292620/suppl/'
def one(f):
 u=base+f;out='analysis/data/'+f
 try:
  with requests.get(u,stream=True,timeout=(20,90)) as r:
   r.raise_for_status();n=0
   with open(out,'wb') as w:
    for c in r.iter_content(262144):
     w.write(c);n+=len(c)
  print(f,n,flush=True);return n
 except Exception as e: print(f,'ERROR',repr(e),flush=True);return 0
with concurrent.futures.ThreadPoolExecutor(3) as ex:
 print(list(ex.map(one,['GSE292620_H2052_counts.txt.gz','GSE292620_H2452_counts.txt.gz','GSE292620_H28_counts.txt.gz'])))
