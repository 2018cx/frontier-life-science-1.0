from pathlib import Path
import pandas as pd, scipy.stats as st
import statsmodels.formula.api as sm
A=Path(__file__).parent
r=pd.read_csv(A/'rppa.download',sep='\t',index_col=0).loc[['ERBB2|HER2','ERBB2|HER2_pY1248']].T.apply(pd.to_numeric,errors='coerce');r.columns=['total','pY'];d=pd.read_csv(A/'tables/tcga_matched.csv',index_col=0).join(r); d=d.dropna(subset=['CNA','total','pY']);d['amp']=(d.CNA==2).astype(int);print('CNA paired phospho',len(d), d.groupby('CNA').pY.agg(['size','median']).to_string(),st.spearmanr(d.CNA,d.pY));print('Phospho vs total',st.spearmanr(d.total,d.pY));print(sm.ols('pY ~ total + amp',data=d).fit(cov_type='HC3').summary2().tables[1].to_string());
