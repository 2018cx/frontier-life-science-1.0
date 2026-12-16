import requests as r,concurrent.futures as c,time,pathlib
base='https://cog.sanger.ac.uk/cmp/download/'
names=['Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip','CRISPR_KO_supplemental_information_20250624.csv','model_list_20261013.csv','driver_mutations_20221208.csv','mutations_summary_latest.csv.gz','growth_rate_20220907.csv']
urls={n:base+n for n in names}|{'sanger_raw.zip':'https://cmp.cog.sanger.ac.uk/download/Project_score_raw_counts.zip'}
def q(item):
 n,u=item;s=time.monotonic()
 try:
  with r.get(u,timeout=(10,30),stream=True,headers={'Range':'bytes=-65536'} if n=='sanger_raw.zip' else {}) as z:
   print(n,'headers',z.status_code,z.headers.get('content-length'),z.headers.get('content-range'),flush=True);z.raise_for_status()
   t=pathlib.Path('data/raw',n)
   with open(str(t)+'.part','wb') as o:
    for b in z.iter_content(256*1024):o.write(b)
   pathlib.Path(str(t)+'.part').replace(t)
   print(n,t.stat().st_size,time.monotonic()-s,flush=True)
 except Exception as e:print(n,repr(e),flush=True)
with c.ThreadPoolExecutor() as ex:list(ex.map(q,urls.items()))
