import urllib.request,urllib.parse,json,zipfile,os,sys,time
for kind in ['Gout','UA']:
 url=f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST001001-GCST002000/GCST00179{0 if kind=="Gout" else 1}/GUGC_MetaAnalysis_Results_{kind}.csv.zip'
 out=f'/app/data/raw/GUGC_MetaAnalysis_Results_{kind}.csv.zip'
 try:
  with urllib.request.urlopen(url,timeout=240) as r,open(out+'.new','wb') as f:
   while True:
    b=r.read(1024*1024)
    if not b:break
    f.write(b)
  z=zipfile.ZipFile(out+'.new');print(kind,z.namelist(),z.testzip())
  n=z.namelist()[0]
  with z.open(n) as f:
   for i,line in enumerate(f):
    print(line.decode()[:1600])
    if i>1:break
  print('size',os.path.getsize(out+'.new'))
  os.rename(out+'.new',out)
 except Exception as e:print(kind,type(e).__name__,e)
