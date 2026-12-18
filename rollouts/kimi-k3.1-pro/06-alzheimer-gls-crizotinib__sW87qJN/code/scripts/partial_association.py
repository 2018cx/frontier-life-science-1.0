import sys
sys.path.insert(0,'/app/analysis/scripts')
from load_microarrays import read_matrix
import pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
x,m=read_matrix('/app/data/GSE106241/GSE106241_series_matrix.txt.gz'); x=np.log2(x.clip(.1))
gls=x.loc['FILL_23_P39766'].to_numpy(); gfap=x.loc['FILL_23_P66593'].to_numpy()
C=sm.add_constant(m[['braak stage','age','sex (1= female, 2= male)','rna quality','apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)']].astype(float).to_numpy())
res=lambda y:y-C@np.linalg.lstsq(C,y,rcond=None)[0]
print('GLS_GFAP_residual_pearson',stats.pearsonr(res(gls),res(gfap)))
print('GLS_GFAP_residual_spearman',stats.spearmanr(res(gls),res(gfap)))
fit=sm.OLS(gls,sm.add_constant(np.column_stack([m['braak stage'].astype(float),gfap,m[['age','sex (1= female, 2= male)','rna quality','apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)']].astype(float)]))).fit()
print('GLS_on_Braak_GFAP_covariates coefficients',fit.params,'p',fit.pvalues)
x=pd.read_csv('/app/analysis/outputs/GSE138852_AD_tests.tsv',sep='\t')
print('snRNA targeted\n',x[(x.cell_type=='astro') & x.gene.isin(['GLS','GFAP','SLC1A2','GLUL','AQP4','INPP5D','GRIN1','GRIA1'])].to_string(index=False))
y=pd.read_csv('/app/analysis/outputs/GSE106241_braak_alldiff.csv.gz',index_col=0)
print('Braak measured probe counts\n',x if False else '')
