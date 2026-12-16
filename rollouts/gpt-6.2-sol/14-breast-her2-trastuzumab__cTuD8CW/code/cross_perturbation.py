from dependency import models, genes, load, stats
m=models()
c=m.join(genes(load('crispr_complete'))[['ERBB2']]).rename(columns={'ERBB2':'CRISPR'})
r=genes(load('demeter_combined').T)[['ERBB2']].rename(columns={'ERBB2':'RNAi'})
y=c.join(r,on='CCLEName').dropna(subset=['copyratio','CRISPR','RNAi'])
print('overlap',len(y),'amp',sum(y.amp),'all',stats.spearmanr(y.CRISPR,y.RNAi))
print(y.groupby('amp')[['CRISPR','RNAi']].corr('spearman').to_string())
