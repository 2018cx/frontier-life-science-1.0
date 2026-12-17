from meta import base
import requests,subprocess,pandas as pd,gzip,time,sys,concurrent.futures as cf
meta=pd.read_table(base/'cat7.tsv').set_index('dataset_id')
def grab(u,f,validator):
 for i in range(5):
  if f.exists() and validator(f):return True
  try:
   proto=['http','https'][i%2]
   r=requests.get(proto+'://'+u,timeout=25);r.raise_for_status();f.write_bytes(r.content)
  except Exception as e:time.sleep(.8)
 return f.exists() and validator(f)
def valid(f):
 try:return len(gzip.open(f).read())>5000
 except:return False
def work(n):
 d='QTD%06d'%int(n); m=meta.loc[d]; u=f'ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{m.study_id}/{d}/{d}'; f=base/(d+'.permuted.tsv.gz')
 if not grab(u+'.permuted.tsv.gz',f,valid):return (d,'failed')
 x=pd.read_table(f);a=x[x.molecular_trait_id=='ENSG00000077238'];print(d,m.sample_group,m.sample_size,a.iloc[0].tolist()[3:] if len(a) else 'absent',flush=True)
 if (len(a) and a.p_beta.iloc[0]<.05) or int(n) in [271,454,356,613,608]:
  idx=base/(d+'.tbi');out='tables/'+d+'.tsv';
  if not grab(u+'.all.tsv.gz.tbi',idx,valid):return (d,'index failed')
  with open(out,'w') as o:
   res=subprocess.run(['python','remote_tabix.py',str(idx),'http://'+u+'.all.tsv.gz','16','27090000','27590000'],stdout=o,stderr=subprocess.PIPE)
  print(d,'regional',res.returncode,res.stderr[-180:],flush=True)
 return (d,'done')
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as e:
  for x in e.map(work,sys.argv[1:]):print(x,flush=True)
