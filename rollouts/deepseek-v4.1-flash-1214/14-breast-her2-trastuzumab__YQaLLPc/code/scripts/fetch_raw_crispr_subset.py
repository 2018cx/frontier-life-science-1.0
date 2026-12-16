import sys,os,re,concurrent.futures,pandas as pd
sys.path.insert(0,'/app/analysis/scripts');from remote_zip import RemoteZip
url='https://cmp.cog.sanger.ac.uk/download/Project_score_raw_counts.zip'
listing=[]
for line in open('/app/analysis/derived/project_score_zip_listing.txt'):
 p=line.strip().split(' ',2); bn=os.path.basename(p[2]);
 if bn.endswith('.read_count.tsv.gz'): listing.append((bn[:-len('.read_count.tsv.gz')],p[2]))
m=pd.read_csv('/app/analysis/raw/model_list_latest.csv',dtype=str)
e=pd.read_csv('/app/analysis/derived/ccle_breast_her2.tsv',sep='\t')
expr=e.set_index('model_name')['ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502'].to_dict()
norm=lambda s:re.sub('[^a-z0-9]','',s.lower())
# exact six-character Project Score prefix, restrict to breast models with RNA and no matched-normal twin
models=[]
for r in m[(m.tissue=='Breast') & (m.cancer_type=='Breast Carcinoma')].itertuples():
 if r.model_name in expr and pd.notna(expr[r.model_name]) and 'MATCHED_NORMAL' not in str(r.CCLE_ID):
  pref=norm(str(r.model_name))[:6]
  fs=[x for x in listing if norm(x[0].split('_c')[0])[:6]==pref]
  if fs: models.append((r.model_name,r.model_id,pref,fs))
# resolve duplicate prefix collisions by exact longest common prefix
models=[x for x in models if not (x[0].startswith('HCC1428') and x[0]!='HCC1428') and not (x[0]=='HCC1395-BL')]
print('models',[(x[0],len(x[3])) for x in models]);
os.makedirs('/app/analysis/raw/raw_counts',exist_ok=True);z=RemoteZip(url);jobs=[]
for name,mid,pref,fs in models:
 for screen,path in fs: jobs.append((name,screen,path))
def one(job):
 name,screen,path=job;out=f'/app/analysis/raw/raw_counts/{screen}.read_count.tsv.gz'
 if os.path.exists(out) and os.path.getsize(out)>100000:return screen,'cached'
 for i in range(4):
  try:
   d=z.read(z.by_name[path]);open(out,'wb').write(d);return screen,len(d)
  except Exception as ex:
   err=ex
 raise err
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
 for i,r in enumerate(ex.map(one,jobs),1):
  if i%10==0 or i==len(jobs):print(i,'/',len(jobs),r,flush=True)
