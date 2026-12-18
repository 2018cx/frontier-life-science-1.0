import itertools
import numpy as np,pandas as pd
c=pd.read_csv('/app/analysis/gse188469_counts_matrix.csv',index_col=0)
m=pd.read_csv('/app/analysis/gse188469_sample_metadata.csv');m=m[m.gsm.isin(c.columns)].copy();m['line']=m.title.str.split(' - ').str[0];m['genotype']=np.where(m.genotype.eq('BRAF V600E-positive'),'V600E','WT');m['hour']=m.title.str.extract(r'\((\d+) h\)').astype(int);m['treatment']=np.where(m.title.str.contains('PLX4032'),'drug','DMSO');m=m.set_index('gsm').loc[c.columns]
nz=(c>0).all(axis=1);gm=np.exp(np.log(c.loc[nz]).mean(axis=1));sf=np.exp(np.log(c.loc[nz].div(gm,axis=0)).median())
ids={'DUSP6':'ENSG00000139318','DUSP4':'ENSG00000120875','DUSP5':'ENSG00000138166','ETV4':'ENSG00000175832','ETV5':'ENSG00000244405','SPRY2':'ENSG00000136158','SPRY4':'ENSG00000187678','FOS':'ENSG00000170345','MKI67':'ENSG00000148773','BRAF':'ENSG00000157764','MAP2K1':'ENSG00000169032'}
logc=np.log2(c.div(sf)+1)
rows=[]
for (line,hour),group in m[(m.hour==24)].groupby(['line','hour']):
 tr=list(group.index[group.treatment.eq('drug')]);co=list(group.index[group.treatment.eq('DMSO')])
 assert len(tr)==len(co)==2
 for symbol,g in ids.items():
  a=logc.loc[g,tr].to_numpy(); b=logc.loc[g,co].to_numpy(); delta=a.mean()-b.mean()
  l=np.r_[a,b]; ds=[]
  for combo in itertools.combinations(range(4),2):
   mask=np.isin(range(4),combo);ds.append(l[mask].mean()-l[~mask].mean())
  p=np.mean(np.abs(ds)>=abs(delta));rows.append((line,group.genotype.iloc[0],hour,symbol,delta,p,p))
 r=pd.DataFrame(rows,columns=['line','genotype','hour','symbol','log2FC','p_six_permutations','permutation_two_sided_p'])
 print(r.pivot(index=['line','genotype','hour'],columns='symbol',values='log2FC').to_string());r.to_csv('/app/analysis/rnaseq_effects_final.csv',index=False)
 core=r[r.symbol.isin(['DUSP6','DUSP4','DUSP5','ETV4','ETV5','SPRY2','SPRY4'])]
 s=core.groupby(['line','genotype','hour']).log2FC.agg(['mean','std']).reset_index();s.to_csv('/app/analysis/rnaseq_core_signature.csv',index=False)
 print('signature\n',s.to_string(index=False));print('sample-permutation p range',r.permutation_two_sided_p.min(),r.permutation_two_sided_p.max())
 v=c.loc['ENSG00000139318'].div(sf)
 for line in ['MaMel21','MaMel63a']:
  tr=m.index[(m.line==line)&(m.hour==24)&m.treatment.eq('drug')];co=m.index[(m.line==line)&(m.hour==24)&m.treatment.eq('DMSO')]
  print('DUSP6',line,'raw normalized controls',v[co].tolist(),'treated',v[tr].tolist())
