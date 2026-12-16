from dep_fetch import A, requests, csv, io, select
from concurrent.futures import ThreadPoolExecutor
base='https://api.figshare.com/v2/file/download/'
sets={'omicsprofiles':51065723,'release_readme':51065795,'seqmap':51065828,'drive':11489675,'drive_meta':11489684,'demeter_readme':13515380,'demeter_models':11489717,'ky_guide':51065258,'ky_count':51065288}
# D2 combined gene scores ID supplied by metadata instead of guessing.
import json
for f in json.load(open(A/'rna1.extra'))['files']:
 n=f['name']
 if n=='D2_DRIVE_gene_dep_scores.csv': sets['drive']=f['id']
 if 'combined' in n.lower() and 'gene_dep_scores' in n.lower(): sets['demeter_combined']=f['id']
def f(k):
 u=base+str(sets[k]); p=A/f'dep_{k}.csv'
 with requests.get(u,stream=True,timeout=(15,75)) as r:
  print(k,r.status_code,r.headers.get('Content-Length'),flush=True);r.raise_for_status();r.raw.decode_content=True
  if k not in ('drive','demeter_combined','ky_count'):
   with open(p,'wb') as o:
    for chunk in r.iter_content(2**20):o.write(chunk)
   return
  inp=csv.reader(io.TextIOWrapper(r.raw,encoding='utf-8-sig',newline='')); h=next(inp); print(k,len(h),h[:6],flush=True)
  if k=='ky_count':
   guides={x['sgRNA'] for x in csv.DictReader(open(A/'dep_ky_guide.csv')) if x['Gene'].split(' (')[0] in select}
   idx=list(range(len(h)))
   print(k,'sel columns',len(idx),flush=True)
  else: idx=list(range(len(h)))
  with open(p,'w',newline='') as o:
   w=csv.writer(o); w.writerow([h[i] for i in idx]); n=0
   for row in inp:
    if k=='ky_count' and row[0] not in guides:continue
    if k.startswith(('drive','demeter')) and row[0].split(' (')[0] not in select:continue
    w.writerow([row[i] for i in idx]); n+=1
  print(k,'rows',n,flush=True)
if __name__=='__main__':
 import sys
 with ThreadPoolExecutor() as e:list(e.map(f,sys.argv[1:]))
