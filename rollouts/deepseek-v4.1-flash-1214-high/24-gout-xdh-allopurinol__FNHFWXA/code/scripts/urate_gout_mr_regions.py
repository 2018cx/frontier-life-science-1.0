import pysam, pandas as pd, numpy as np, re, sys, json
from scipy.stats import norm
U='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319906/harmonised/GCST90319906.h.tsv.gz'
G='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_M13_GOUT.gz'
ut=pysam.TabixFile(U,index=U+'.tbi'); gt=pysam.TabixFile(G,index=G+'.tbi')
regions=[
 ('SLC2A9','4',9700000,10000000),('ABCG2','4',88000000,88250000),
 ('SLC22A12_SLC22A11','11',64300000,64600000),('SLC17A3','6',25800000,26000000),
 ('GCKR','2',27400000,27700000),('SLC22A13','3',38150000,38350000),
 ('PDZK1','1',145600000,145800000),('SLC2A12','6',133900000,134100000),
 ('HNF4A','20',44300000,44500000),('MLXIPL','7',73500000,73700000)]
u_cols=['chromosome','pos','effect','other','beta','se','eaf','p','variant_id','rsid','ci_upper','ci_lower','hm_conv','hm_code']
g_cols=['chrom','pos','ref','alt','rsid','nearest','p','mlogp','beta','se','af','af_cases','af_controls']
out=[]
for name,ch,s,e in regions:
    print('query',name,flush=True)
    # urate
    ur=[]
    for l in ut.fetch(ch,s,e):
      x=l.split('\t'); d=dict(zip(u_cols,x)); d['pos']=int(d['pos']);d['p']=float(d['p'])
      if d['p']<5e-8:ur.append(d)
    ur.sort(key=lambda x:x['p'])
    # outcome index in window
    go={}
    for l in gt.fetch(ch,s,e):
      x=l.split('\t'); d=dict(zip(g_cols,x));d['pos']=int(d['pos']);d['p']=float(d['p']);go[(d['pos'],d['ref'],d['alt'])]=d
    chosen=None
    for d in ur:
      key=(d['pos'],d['other'],d['effect'])
      if key in go: chosen=(d,go[key]);break
      key=(d['pos'],d['effect'],d['other'])
      if key in go: chosen=(d,go[key]);break
    if chosen:
      d,o=chosen; sign=1 if (o['ref'],o['alt'])==(d['other'],d['effect']) else -1
      # sign above: gout beta is alt. If urate effect==alt and ref==other, +1
      sign=1 if (o['ref'],o['alt'])==(d['other'],d['effect']) else -1
      row={'region':name,'variant':d['variant_id'],'rsid':d['rsid'],'urate_pos':d['pos'],'ref':d['other'],'alt':d['effect'],'urate_beta':float(d['beta']),'urate_se':float(d['se']),'urate_p':float(d['p']),'gout_pos':o['pos'],'gout_beta':sign*float(o['beta']),'gout_se':float(o['se']),'gout_p':float(o['p'])}
      out.append(row); print(row,flush=True)
    else: print('no matched urate peak',name,len(ur),flush=True)
pd.DataFrame(out).to_csv('/app/analysis/out/urate_gout_regional_instruments.tsv',sep='\t',index=False)
