import sys, gzip
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
OUT=Path('/app/analysis/outputs');ROOT=Path('/app')
# Reference disease coefficient, derived only from adjusted Braak effect.
effects=pd.read_csv(OUT/'GSE106241_braak_alldiff.csv.gz',index_col=0)
effects['gene']=effects.gene.astype(str).str.strip();effects=effects[~effects.gene.isin(['','nan','<NA>'])]
d=effects.groupby('gene').effect.median()
for plate in ['PF003','FR']:
 counts=pd.read_csv(ROOT/'data'/f'GSE97460/GSE97460_{plate}.cts.txt.gz',sep='\t',index_col=0)
 m=pd.read_csv(ROOT/'data'/'GSE97460'/'metadata.tsv',sep='\t')
 if plate=='PF003':m=m[m.file.str.startswith('PF003_',na=False)].set_index('title').reindex(counts.columns)
 else:
  m=m[m.file.str.startswith('FR',na=False)].copy();m['number']=m.title.str.extract(r'(\d+)').astype(int)[0];m=m.sort_values('number');m.index=counts.columns
 cp=np.log2((counts+.5)/(counts.sum()+.5)*1e6)
 cp=cp[cp.mean(axis=1)>1]
 cp=cp[cp.std(axis=1,ddof=0)>1e-7]
 shared=d.index.intersection(cp.index);d=d.loc[shared];cp=cp.loc[shared]
 up=d.nlargest(100).index;down=d.nsmallest(100).index
 cp0=cp.loc[:,m.drug.eq('DMSO')];cp1=cp.loc[:,m.drug.eq('Crizotinib')]
 lfc=cp1.mean(axis=1)-cp0.mean(axis=1);rank=lfc.rank(pct=True)
 obs=-(rank.loc[up].mean()+(1-rank.loc[down]).mean())/2
 print(plate,len(shared),'Criz filtered logFC',lfc.get('GLS'),'Reversal',obs,'rho',stats.spearmanr(d,lfc).statistic,flush=True)
 allbg=cp.loc[:,np.zeros(cp.shape[1],dtype=bool)]
 records=[]
 for drug in m.drug.unique():
  if drug=='DMSO':continue
  tr=m.drug.eq(drug);ct=m.drug.eq('DMSO');l=cp.loc[:,tr].mean(axis=1)-cp.loc[:,ct].mean(axis=1);r=l.rank(pct=True)
  s=-(r.loc[up].mean()+(1-r.loc[down]).mean())/2
  records.append(dict(plate=plate,drug=drug,n=int(tr.sum()),GLS_log2FC=l.get('GLS'),score=s,rho=stats.spearmanr(d,l).statistic))
  print(drug,'n',tr.sum(),'GLS',l.get('GLS'),'score',s,flush=True)
 if plate=='FR':
  rng=np.random.default_rng(419)
  randomN=1000
  # Leave crizotinib + DMSO untouched; randomly draw balanced pairs of other treated samples.
  others=np.array([i for i,x in enumerate(m.drug) if x not in ['DMSO','Crizotinib']])
  background=np.column_stack([cp.loc[:,m.drug.eq('DMSO')].mean(axis=1).to_numpy()]);
  actual_criz_col=np.where(m.drug.to_numpy()=='Crizotinib')[0];dmso_col=np.where(m.drug.to_numpy()=='DMSO')[0]
  # The empirical null for any mean expression vector is sample-level, not independent molecules.
  null=[]
  for _ in range(randomN):
   choices=rng.choice(others,2,replace=False)
   b=cp.iloc[:,choices].mean(axis=1)
   rank=(-b).rank(pct=True)
   null.append(-(rank.loc[up].mean()+(1-rank.loc[down]).mean())/2)
  null=np.asarray(null)
  print('FR background-only enrichment score quantiles',np.quantile(null,[.025,.25,.5,.75,.975]),'p_obs_less',(sum(null<=obs)+1)/(len(null)+1),flush=True)
  print('Warning background null expresses shared treatment covariance, not a crizotinib-specific null',flush=True)
 if plate=='PF003':
  records_df=pd.DataFrame(records);print(records_df.to_string(index=False),flush=True)
# Same-assay U87 correlations to actual brain signature re-expressed disease coeff on crush vectors.
for plate in ['U87PS1A','U87PS1B']:
 frame=pd.read_csv(OUT/f'{plate}_logCPM_foldchanges.tsv',sep='\t',index_col=0,compression='gzip')
 meta=pd.read_csv(OUT/f'{plate}_labelled_samples.tsv',sep='\t').set_index('Unnamed: 0');frame=frame.loc[:,~meta.drug.isin(['DMSO','UNTREATED'])]
 shared=d.index.intersection(frame.index);dr=d.loc[shared];common=frame.loc[shared]
 tr_col=[c for c in frame if meta.loc[c,'drug']=='Crizotinib'][0]
 # Empirical drug null uses within-plate compounds with identical logCPM normalization.
 for c in [tr_col]:
  rho=stats.spearmanr(common[c],dr).statistic
  vals=common.corrwith(dr,method='spearman')
  print(plate,'criz_gene_corr',rho,'rank',(vals<=rho).sum()/len(vals),'ncompounds',len(vals),flush=True)
