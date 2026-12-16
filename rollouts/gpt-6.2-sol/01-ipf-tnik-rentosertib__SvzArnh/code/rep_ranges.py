import concurrent.futures,requests,pathlib,time,os
D=pathlib.Path('data'); root='https://ftp.ncbi.nlm.nih.gov/geo/series/'
urls={
'GSE150910.counts.gz':(root+'GSE150nnn/GSE150910/suppl/GSE150910_gene-level_count_file.csv.gz',8117424),
'GSE199152.counts.gz':(root+'GSE199nnn/GSE199152/suppl/GSE199152_GeneCount.tsv.gz',5907026),
'GSE24206.matrix.gz':(root+'GSE24nnn/GSE24206/matrix/GSE24206_series_matrix.txt.gz',7111843),
'GSE10667.matrix.gz':(root+'GSE10nnn/GSE10667/matrix/GSE10667_series_matrix.txt.gz',8514838),
'GSE53845.matrix.gz':(root+'GSE53nnn/GSE53845/matrix/GSE53845_series_matrix.txt.gz',5548677)}
def f(arg):
 k,(u,n)=arg
 for a in range(2):
  try:
   if (D/k).stat().st_size==n:return
   if (D/k).stat().st_size!=4000000:continue
   o=[]
   for st in range(4000000,n,4000000):
    en=min(n,st+4000000)-1
    for q in [u+'?x=1',u,u+'?try=2']:
     r=requests.get(q,headers={'Range':f'bytes={st}-{en}'},timeout=20); print(k,st,r.status_code,len(r.content),r.headers.get('Content-Range'),flush=True)
     if r.status_code==206 and r.headers.get('Content-Range')==f'bytes {st}-{en}/{n}' and len(r.content)==en-st+1:o.append(r.content);break
    else:raise RuntimeError(st)
   with (D/k).open('ab') as w:
    for c in o:w.write(c)
   return
  except Exception as e:print(k,e,flush=True);time.sleep(1)
list(concurrent.futures.ThreadPoolExecutor().map(f,urls.items()))
