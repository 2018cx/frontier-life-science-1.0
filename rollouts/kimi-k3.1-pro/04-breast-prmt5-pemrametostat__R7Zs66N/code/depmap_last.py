import pandas as pd,numpy as np
from scipy import stats
base='/app/analysis/'
ef=pd.concat(pd.read_csv(base+'depmap24q2/CRISPRGeneEffect.csv',usecols=lambda c:c in ['Unnamed: 0','PRMT5 (10419)'],chunksize=200)).set_index('Unnamed: 0')['PRMT5 (10419)']
cols=['ModelID','CellLineName','OncotreeLineage','LegacySubSubtype']
m=pd.read_csv(base+'depmap24q2/Model.csv',usecols=cols).set_index('ModelID')
rna=pd.concat(pd.read_csv(base+'depmap24q2/OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=['Unnamed: 0','ESR1 (2099)','RB1 (5925)'],chunksize=500)).set_index('Unnamed: 0')
cn=pd.concat(pd.read_csv(base+'depmap24q2/OmicsCNGene.csv',usecols=['Unnamed: 0','RB1 (5925)'],chunksize=100)).set_index('Unnamed: 0').rename(columns={'RB1 (5925)':'RB1copy'})
d=pd.DataFrame({'effect':ef}).join(m).join(rna).join(cn);d=d[d.OncotreeLineage=='Breast'];d['ER_meta']=d.LegacySubSubtype.fillna('').str.startswith('ERpos');d['ER_RNA']=d['ESR1 (2099)']>1
for label,x in [('all',d[d.effect.notna()]),('ER_meta',d[d.effect.notna()&d.ER_meta]),('ER_RNA',d[d.effect.notna()&d.ER_RNA])]:
 print(label,'N',len(x),'MEAN',x.effect.mean(),'MED',x.effect.median())
 for cutoff in [.25,.35,.5]:
  y=x[x.RB1copy<cutoff];z=x[x.RB1copy>=cutoff];print('cut',cutoff,'loss',len(y),'intact',len(z),'LOSSNAMES',y.CellLineName.tolist(),'lossmean',y.effect.mean(),'intactmean',z.effect.mean(),'MW_p',stats.mannwhitneyu(y.effect,z.effect).pvalue if len(y)>2 and len(z)>0 else None)
f=pd.read_pickle(base+'breast_gene_effects.pkl')
print('MATRIX_DIM',f.shape,'dtype',f['PRMT5 (10419)'].dtype);print('51_PRMT_MIN',f['PRMT5 (10419)'].min())
for label,ids in [('all',d[d.effect.notna()].index),('ER',d[d.effect.notna()&d.ER_meta].index)]:
 x=f.reindex(ids);x=x[x['PRMT5 (10419)'].notna()];print(label,'N',len(x),'median',x['PRMT5 (10419)'].median())
 if len(x):print('RANK',x.median().rank().loc['PRMT5 (10419)'],'GENES',len(x.columns))
