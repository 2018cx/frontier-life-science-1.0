import sys,os,shutil
sys.path.insert(0,'/app/analysis');from remotezip import HTTPFile
import zipfile
url,pattern,out=sys.argv[1:]
f=HTTPFile(url);z=zipfile.ZipFile(f)
for i in z.infolist():
 if pattern in i.filename:
  with z.open(i) as src, open(out,'wb') as dst:shutil.copyfileobj(src,dst)
  print(out,os.path.getsize(out))
