import requests, concurrent.futures as cf, pathlib, sys, hashlib, os, time
p=pathlib.Path('data/raw'); part=p/'segments';part.mkdir(exist_ok=True)
inputs={
 'score':('https://cmp.cog.sanger.ac.uk/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip',198873260,'Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip'),
 'gene':('https://api.figshare.com/v2/file/download/51064667',428678699,'CRISPRGeneEffect.csv'),
 'maf':('https://api.figshare.com/v2/file/download/51065741',98439503,'OmicsSomaticMutationsMAFProfile.maf')}

def get(k,a,b):
 u,l,n=inputs[k]; f=part/f'{k}_{a}_{b}';
 if f.exists() and f.stat().st_size==b-a+1:return f
 for i in range(3):
  try:
   if k=='score':u2=u+f'?range={a}' if i else u
   else:u2=(u if i!=1 else u.replace('api.figshare.com/v2/file/download','ndownloader.figshare.com/files'))+f'?range={a}'
   t=time.monotonic(); z=requests.get(u2,headers={'Range':f'bytes={a}-{b}'},timeout=(12,60));z.raise_for_status(); assert z.headers.get('Content-Range')==f'bytes {a}-{b}/{l}' and len(z.content)==b-a+1,(z.status_code,z.headers.get('Content-Range'),len(z.content)); f.write_bytes(z.content);print(k,a,b,'ok',round(time.monotonic()-t,1),flush=True);return f
  except Exception as e:print(k,a,i,repr(e),flush=True)
 raise RuntimeError((k,a,b))
if __name__=='__main__':
 k=sys.argv[1];u,l,n=inputs[k]; s=int(sys.argv[2]); end=int(sys.argv[3]) if len(sys.argv)>3 else l
 jobs=[(k,a,min(a+s-1,end-1)) for a in range(0,end,s)]
 with cf.ThreadPoolExecutor(max_workers=min(40,len(jobs))) as ex:
  ff=list(ex.map(lambda x:get(*x),jobs))
 dest=p/n if end==l else p/(k+'_prefix');tmp=dest.with_suffix('.segmented')
 with tmp.open('wb') as f:
  for x in ff:f.write(x.read_bytes())
 tmp.replace(dest);print(dest,dest.stat().st_size,flush=True)
