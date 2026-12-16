import pandas as pd,numpy as np,gzip,pyliftover
lo=pyliftover.LiftOver('chain.gz');rows=[]
try:
 with gzip.open('local.gz','rt') as f:
  next(f)
  for l in f:
   a=l.split();
   if len(a)==13:rows.append(a)
except EOFError:pass
f=pd.DataFrame(rows,columns=gzip.open('fin.gz','rt').readline().split());f[['pos','pval','beta','sebeta']]=f[['pos','pval','beta','sebeta']].apply(pd.to_numeric);print(f.pos.min(),f.pos.max());g=f.query('1970780<=pos<=2697950');print(len(g),g.nsmallest(1,'pval').to_string(index=False));
for t in ['sbp','dbp']:
 d=pd.read_table(t+'.tsv');g=d.query('2162152<pos<=2807116').dropna(subset='neglog10_pval_meta_hq');print(t,len(g),sum(g.neglog10_pval_meta_hq>-np.log10(5e-8)));print(g[g.pos.isin([2423620,2519416])].iloc[:,:8].to_string(index=False));
 for p in [2423620,2519416]:
  pos=lo.convert_coordinate('chr12',p-1)[0];print(pos, f[f.pos==pos[1]+1].to_string(index=False));print('p',10**-g[g.pos==p].neglog10_pval_meta_hq.iloc[0])
