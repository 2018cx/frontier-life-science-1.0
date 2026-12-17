from moreqtl import *
def iso(n):
 d='QTD%06d'%int(n);m=meta.loc[d];u=f'ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{m.study_id}/{d}/{d}';f=base/(d+'.iso.gz');
 if not grab(u+'.permuted.tsv.gz',f,valid):print(n,'fail');return
 a=pd.read_table(f,dtype=str);hit=a[a.iloc[:,:2].apply(lambda c:c.str.contains('ENSG00000077238')).any(axis=1)];print(n,m.sample_group,m.quant_method,len(hit),hit.to_string(index=False)[:660],flush=True)
 if len(hit) and hit.p_beta.astype(float).min()<.01:
  idx=base/(d+'.cc.tbi');out='tables/'+d+'.cc.tsv'
  if not grab(u+'.cc.tsv.gz.tbi',idx,valid):print(d,'index failed');return
  with open(out,'w') as o:
   res=subprocess.run(['python','remote_tabix.py',str(idx),'http://'+u+'.cc.tsv.gz','16','27090000','27590000'],stdout=o,stderr=subprocess.PIPE)
  print(d,'regional',res.returncode,res.stderr[-150:],flush=True)
with cf.ThreadPoolExecutor(3) as e:list(e.map(iso,[275,360,458,273,358,456,272,357,455]))
