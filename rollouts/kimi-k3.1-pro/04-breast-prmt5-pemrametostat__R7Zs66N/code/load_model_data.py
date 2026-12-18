import pandas as pd,numpy as np,json,pathlib,hashlib
root='/app/analysis/depmap24q2/'
out=pathlib.Path('/app/analysis')
for f in ['CRISPRGeneEffect.csv','Model.csv','OmicsCNGene.csv','OmicsExpressionProteinCodingGenesTPMLogp1.csv','OmicsSomaticMutations.csv']:
 p=pathlib.Path(root+f);print('INPUT',f,hashlib.md5(p.read_bytes()).hexdigest(),p.stat().st_size)
columns=pd.read_csv(root+'OmicsExpressionProteinCodingGenesTPMLogp1.csv',nrows=0).columns
cols=[0]+[i for i,c in enumerate(columns) if c in ['ESR1 (2099)','FOXA1 (3169)','PGR (5241)','GATA3 (2625)','ERBB2 (2064)','AR (367)','PRMT5 (10419)','WEE1 (7465)','RB1 (5925)']]
keep_s=['ModelID','CellLineName','OncotreeLineage','OncotreePrimaryDisease','LegacyMolecularSubtype','LegacySubSubtype','DepmapModelType']
m=pd.read_csv(root+'Model.csv',usecols=keep_s)
breast=m[m.OncotreeLineage=='Breast'].copy(); ids=set(breast.ModelID)
rna=pd.concat(pd.read_csv(root+'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=cols,chunksize=100));rna=rna[rna['Unnamed: 0'].isin(ids)].set_index('Unnamed: 0');print('RNA',rna.shape)
cn=pd.concat(pd.read_csv(root+'OmicsCNGene.csv',usecols=[0]+[i for i,c in enumerate(pd.read_csv(root+'OmicsCNGene.csv',nrows=0).columns) if c in ['RB1 (5925)','PRMT5 (10419)','WEE1 (7465)','ESR1 (2099)']],chunksize=100));cn=cn[cn['Unnamed: 0'].isin(ids)].set_index('Unnamed: 0');print('CN',cn.shape)
mut=pd.concat(pd.read_csv(root+'OmicsSomaticMutations.csv',usecols=['ModelID','HugoSymbol','MolecularConsequence','VariantType','ProteinChange','LikelyLoF'],chunksize=100));print(mutation:=mut.columns.tolist());mut=mut[mut['HugoSymbol'].str.strip()=='RB1'];print(mut.to_string(index=False))
rna=breast.set_index('ModelID').join(rna).join(cn,rsuffix='_cn')
rna.to_csv(out/'breast_measurements.csv')
cols=pd.read_csv(root+'CRISPRGeneEffect.csv',nrows=0).columns
keep=[0]+[i for i,c in enumerate(cols) if c in ['PRMT5 (10419)','RB1 (5925)','ESR1 (2099)','WEE1 (7465)','PRMT1 (3276)','PRMT6 (55170)','MEP50 (79084)','WDR77 (55162)','MYC (4609)','BRCA1 (672)','BRCA2 (675)','CDK4 (1019)','CCND1 (595)','RPL23A (6147)','EIF3B (8662)','SF3B3 (23450)','POLR2A (5430)']]
ef=pd.concat(pd.read_csv(root+'CRISPRGeneEffect.csv',usecols=keep,chunksize=100)).set_index('Unnamed: 0');assert ef.index.is_unique
assert set(ef.columns)==set(cols[i] for i in keep)
# Restrict complete-gene ranks to breast models; full matrix loads a few MB, not shared with unrelated models:
full=pd.read_csv(root+'CRISPRGeneEffect.csv');full=full[full['Unnamed: 0'].isin(ids)].set_index('Unnamed: 0');print('FULL',full.shape)
full.to_pickle(out/'breast_gene_effects.pkl')
ef.to_csv(out/'breast_effects_covariates.csv')
