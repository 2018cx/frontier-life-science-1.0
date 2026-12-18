import re,json
import numpy as np,pandas as pd
from scipy.stats import ttest_1samp,ttest_ind,wilcoxon
from statsmodels.stats.multitest import multipletests

root='/app/data/geo/';out='/app/analysis/outputs/'
s=open(root+'GSE261239_samples.txt').read(); metadata=[]
for block in s.split('^SAMPLE = ')[1:]:
 title=re.search(r'^!Sample_title = (.*)',block,re.M)[1]
 description=re.search(r'^!Sample_description = (SS[0-9]+)',block,re.M)[1]
 disease=re.search(r'disease state: (.*)',block)[1]
 treatment=re.search(r'treatment: (.*)',block)[1]
 time=re.search(r'time point: (.*) min',block)[1]
 metadata.append({'sample':description,'person':title.split(';')[0],'pair':title.split(';')[1],'disease':disease,'treatment':treatment,'time':int(time),'pollen_column':title.split(';')[0]+'_'+title.split(';')[1]})
meta=pd.DataFrame(metadata)
matrices=[]
for name,file in [('Allergic','GSE261239_allergic_counts.tsv.gz'),('Non-allergic','GSE261239_control_counts.tsv.gz')]:
 d=pd.read_csv(root+file,sep='\t').set_index('GeneSymbol')[meta.loc[meta.disease==name,'sample']]
 totals=d.sum(); sf=totals/totals.mean()
 v=np.log2(d.div(sf,axis=1)+.5)
 v.columns=meta.loc[meta.disease==name,'pollen_column']
 matrices.append(v)
 print(name,'library-size-normalized log2 scale total-count median',int(totals.median()),'sf range',sf.min(),sf.max())
gx=pd.concat(matrices,axis=1); dmeta=meta.set_index('pollen_column')
features=['HRH1','HRH2','SCN9A','TRPV1','NTRK1','IL33','POSTN','CLC','HRH3','HRH4']
# Use N5 only as absent candidates; no such sample exists.
print('feature means by subgroup');print(pd.concat([gx.loc[[g for g in features if g in gx.index]].mean(axis=1).rename('mean'),(gx.loc[[g for g in features if g in gx.index]]>0.5).mean(axis=1).rename('detected_fraction')],axis=1).to_string())
print('\nHRH1 all 46 values\n',gx.loc['HRH1'].to_string())
pairs=[]
for key,row in dmeta.iterrows():
 if row.pair=='N2':
  a=gx.loc['HRH1',key];b=gx.loc['HRH1',key.replace('N2','N1')]
  pairs.append({'disease':row.disease,'time':row.time,'HRH1_log2FC':a-b})
pairs=pd.DataFrame(pairs);print('\npaired HRH1',pairs.to_string(index=False))
for group,sub in pairs.groupby(['disease','time']):
 print('HRH1',group,'n',len(sub),'mean',sub.HRH1_log2FC.mean(),'t',ttest_1samp(sub.HRH1_log2FC,0))
# Paired t-test per gene, plus Q-Q test and non-allergic controls. Exact N determined from metadata, not labels.
results=[]
for t in sorted(meta.loc[meta.pair=='N2','time'].unique()):
 for disease in ['Allergic','Non-allergic']:
  target=meta[(meta.disease==disease)&(meta.pair=='N2')&(meta.time==t)].pollen_column.tolist()
  baseline=[x.replace('N2','N1') for x in target]
  delta=gx[target].values-gx[baseline].values
  tstat,pvals=ttest_1samp(delta,0,axis=1)
  good=np.isfinite(pvals)
  outrows=pd.DataFrame({'GeneSymbol':gx.index,'time':t,'disease':disease,'n':len(target),'log2FC':delta.mean(axis=1),'t':tstat,'p':pvals})
  outrows['padj']=np.nan;outrows.loc[good,'padj']=multipletests(pvals[good],method='fdr_bh')[1]
  results.append(outrows.loc[outrows.GeneSymbol.isin(features)]);outrows.to_csv(f'{out}paired_{disease}_T{t}.tsv',sep='\t',index=False)
  print('paired contrasts',disease,t,'N',len(target),'features');print(results[-1].to_string(index=False))
  sig=(outrows.padj<.05)&outrows.padj.notna(); print('BH significant',sig.sum(),'up',(sig&(outrows.log2FC>0)).sum(),'down',(sig&(outrows.log2FC<0)).sum())
pd.concat(results).to_csv(out+'feature_results.tsv',sep='\t',index=False)
# 2h results available for 3 allergic and 3 non-allergic donors
A=pd.read_csv(out+'paired_Allergic_T120.tsv',sep='\t').set_index('GeneSymbol');C=pd.read_csv(out+'paired_Non-allergic_T120.tsv',sep='\t').set_index('GeneSymbol')
for g in ['SERPINB2','IL33','POSTN','CCL26']:
 print('2h candidate',g,'allergic',A.loc[g,['log2FC','p','padj']].to_dict(),'control',C.loc[g,['log2FC','p','padj']].to_dict())
