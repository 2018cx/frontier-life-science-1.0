import pandas as pd,numpy as np,pathlib
root=pathlib.Path('/app/analysis/depmap24q2')
header=pd.read_csv(root/'CRISPRGeneEffect.csv',nrows=0).columns
keep=['Unnamed: 0','PRMT5 (10419)','RB1 (5925)','ESR1 (2099)','WEE1 (7465)','PRMT1 (3276)','PRMT6 (55170)','MYC (4609)','CCND1 (595)']
ef=pd.concat(pd.read_csv(root/'CRISPRGeneEffect.csv',usecols=lambda c:c in keep,chunksize=100)).set_index('Unnamed: 0');assert len(ef.columns)==8
ef.to_csv('/app/analysis/breast_effects_covariates.csv')
full=pd.read_csv(root/'CRISPRGeneEffect.csv');meta=pd.read_csv(root/'Model.csv',usecols=['ModelID','OncotreeLineage']);breast=set(meta[meta.OncotreeLineage=='Breast'].ModelID)
full=full[full['Unnamed: 0'].isin(breast)].set_index('Unnamed: 0')
full.to_pickle('/app/analysis/breast_gene_effects.pkl')
print('FULL_SHAPE',full.shape)
print('PRMT5_DESCRIBE',full['PRMT5 (10419)'].describe())
