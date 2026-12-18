import pandas as pd,numpy as np,pathlib
from scipy import stats
out=pathlib.Path('/app/analysis');root=out/'depmap24q2'
m=pd.read_csv(root/'Model.csv',usecols=['ModelID','CellLineName','OncotreeLineage','LegacySubSubtype']).set_index('ModelID');brep=root/'OmicsExpressionProteinCodingGenesTPMLogp1.csv'
rna=pd.concat(pd.read_csv(brep,usecols=lambda c:c in ['Unnamed: 0','ESR1 (2099)','RB1 (5925)','FOXA1 (3169)','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed: 0');rna.columns=[x+'_rna' for x in rna.columns]
cn=pd.concat(pd.read_csv(root/'OmicsCNGene.csv',usecols=lambda c:c in ['Unnamed: 0','RB1 (5925)'],chunksize=100)).set_index('Unnamed: 0');cn.columns=[x+'_cn' for x in cn.columns]
eff=pd.read_csv('/app/analysis/breast_effects_covariates.csv',index_col=0);d=m.join(rna).join(cn).join(eff);d=d[d.OncotreeLineage=='Breast'];d['er']=d.LegacySubSubtype.fillna('').str.startswith('ERpos');d['loss']=d['RB1 (5925)_cn']<.25
for label,msk in [('er',d.er),('er_or_rna',d.er | (d['ESR1 (2099)_rna']>1)),('breast',pd.Series(True,index=d.index))]:
 g=d[msk & d['PRMT5 (10419)'].notna()];print(label,'n',len(g),'loss',g.loss.sum());print(g[['CellLineName','PRMT5 (10419)','RB1 (5925)_cn','RB1 (5925)_rna','ESR1 (2099)_rna']].to_string())
 if g.loss.sum()>=3:
  print('LOSSVSREST',stats.mannwhitneyu(g[g.loss]['PRMT5 (10419)'],g[~g.loss]['PRMT5 (10419)']).pvalue,'N',g.loss.sum(),len(g))
  for a in ['PRMT5 (10419)','WEE1 (7465)','PRMT1 (3276)','PRMT6 (55170)']:
   print(a,'MEAN LOSS',g[g.loss][a].mean(),'intact',g[~g.loss][a].mean())
full=pd.read_pickle(out/'breast_gene_effects.pkl');print('FULL',full.shape)
for lab,g in [('all',d),('er',d[d.er]),('er_or_rna',d[d.er|(d['ESR1 (2099)_rna']>1)])]:
 x=full.loc[full.index.intersection(g.index)];med=x.median();rr=med.rank();print(lab,len(x),'PRMT5Median',med['PRMT5 (10419)'],'rank',rr['PRMT5 (10419)'],'N',len(med))
