import sys,os,re,time,concurrent.futures as cf
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
out='/app/data/raw/late';os.makedirs(out,exist_ok=True)
s=open('/app/data/raw/GSE352490_1.txt').read().split('^SAMPLE = ')
items=[]
for b in s[1:]:
 acc=b.split('\n')[0].strip(); title=re.search(r'!Sample_title = (.*)',b).group(1)
 files=re.findall(r'!Sample_supplementary_file = (.*)',b)
 for u in files:
  if 'cell_feature_matrix.h5' in u or 'cell_metadata.csv.gz' in u:
   name=u.split('/')[-1];items.append((u.replace('ftp://','https://'),os.path.join(out,name)))
print('items',len(items))
def dl(x):
 u,d=x
 if os.path.exists(d) and os.path.getsize(d)>1000:return d,'exists'
 for i in range(8):
  try:
   r=requests.get(u,timeout=120)
   if r.status_code==200:open(d,'wb').write(r.content);return d,len(r.content)
  except Exception as e:time.sleep(2)
 return d,'failed'
with cf.ThreadPoolExecutor(max_workers=6) as ex:
 for r in ex.map(dl,items):print(r,flush=True)
