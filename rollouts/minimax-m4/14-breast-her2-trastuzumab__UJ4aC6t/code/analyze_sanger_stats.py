import pandas as pd,numpy as np,csv
from scipy import stats
from statsmodels.stats.contingency_tables import Table2x2
base='/app/analysis/geo'; CHR='17'; START=39688000; END=39728000
cn=pd.read_csv(base+'/sanger_copy_number.csv',low_memory=False); cn['Chromosome']=cn.Chromosome.astype(str).str.replace('chr','',regex=False)
x=cn[(cn.Chromosome==CHR)&(cn.End>=START)&(cn.Start<=END)].copy(); x['overlap']=np.minimum(x.End,END)-np.maximum(x.Start,START); x=x[x.overlap>0]; x['weighted']=x.overlap*x.Segment_Mean
agg=x.groupby('DepMap_ID',as_index=False).agg(weighted=('weighted','sum'),overlap=('overlap','sum'),nseg=('Segment_Mean','size'),max_seg=('Segment_Mean','max')); agg['cn_ratio']=agg.weighted/agg.overlap
with open(base+'/sanger_gene_effect.csv') as f: h=next(csv.reader(f)); j=h.index('ERBB2 (2064)')
ge=pd.read_csv(base+'/sanger_gene_effect.csv',usecols=[0,j],low_memory=False).rename(columns={'Unnamed: 0':'ModelID','ERBB2 (2064)':'effect'})
with open(base+'/sanger_gene_dependency.csv') as f: h=next(csv.reader(f)); j=h.index('ERBB2 (2064)')
gd=pd.read_csv(base+'/sanger_gene_dependency.csv',usecols=[0,j],low_memory=False).rename(columns={'line':'ModelID','Unnamed: 0':'ModelID','ERBB2 (2064)':'dependency'})
m=pd.read_csv(base+'/model_23q2.csv',low_memory=False)
d=m.merge(agg,left_on='ModelID',right_on='DepMap_ID',how='inner').merge(ge,on='ModelID',how='left').merge(gd,on='ModelID',how='left')
d['breast']=d.OncotreeLineage.eq('Breast')
b=d[d.breast & d.effect.notna() & d.cn_ratio.notna()].copy()
print('SANGER breast complete n',len(b))
print(b[['ModelID','CellLineName','LegacyMolecularSubtype','cn_ratio','effect','dependency']].sort_values('cn_ratio',ascending=False).to_string(index=False))
for c in ['cn_ratio','effect','dependency']: print(c,b[c].describe(percentiles=[.1,.25,.5,.75,.9,.95]).to_string())
for xcol in ['cn_ratio']:
 print('spearman',xcol,'effect',stats.spearmanr(b[xcol],b.effect,nan_policy='omit')); print('spearman',xcol,'dependency',stats.spearmanr(b[xcol],b.dependency,nan_policy='omit'))
for th in [1.5,2.0,3.0,5.0]:
 g=b.cn_ratio>=th
 print('\nCN ratio threshold',th,'n high',int(g.sum()),'low',int((~g).sum()))
 for c in ['effect','dependency']:
  xx=b.loc[g,c]; yy=b.loc[~g,c]; print(c,'high med',float(xx.median()),'low med',float(yy.median()),'MWU',stats.mannwhitneyu(xx,yy,alternative='two-sided'))
 for pcut in [0.5,0.9]:
  tab=pd.crosstab(g,b.dependency>=pcut); t=Table2x2(tab.values); print('dep>=',pcut,tab.to_dict(),'OR',float(t.oddsratio),'p',float(t.log_oddsratio_pvalue()))
# overlap concordance with DepMap
bd=pd.read_csv('depmap_breast_erbb2_complete.tsv',sep='\t')
o=b.merge(bd[['ModelID','effect','dependency','cn_log2','expr_log2_tpm']],on='ModelID',suffixes=('_sanger','_depmap'))
print('\nOVERLAP',len(o)); print(o[['ModelID','CellLineName','effect_sanger','effect_depmap','dependency_sanger','dependency_depmap','cn_ratio','cn_log2']].to_string(index=False))
if len(o)>2:
 print('effect pearson',stats.pearsonr(o.effect_sanger,o.effect_depmap),'spearman',stats.spearmanr(o.effect_sanger,o.effect_depmap))
 print('dependency pearson',stats.pearsonr(o.dependency_sanger,o.dependency_depmap),'spearman',stats.spearmanr(o.dependency_sanger,o.dependency_depmap))
b.to_csv('sanger_breast_erbb2_complete.tsv',sep='\t',index=False)
