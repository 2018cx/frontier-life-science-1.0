from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
ROOT=Path(__file__).resolve().parent.parent
A=ROOT/'analysis'
D=ROOT/'data'
# Fixed panels. Shared IFN-responsive genes are possible; the scores are not assays of kinase activity.
PANELS={
 'IFN_I':'IFI6 IFI27 IFI44 IFI44L IFIT1 IFIT2 IFIT3 ISG15 MX1 MX2 OAS1 OAS2 OAS3 OASL RSAD2 USP18'.split(),
 'IFN_II':'CIITA CXCL9 GBP1 GBP2 GBP5 IDO1 IRF1 TAP1 PSMB9'.split(),
 'NFkB':'CCL2 CCL3 ICAM1 IL1B NFKBIA PTGS2 RELB TNFAIP3'.split(),
 'Housekeeping':'ACTB EEF1A1 GAPDH HPRT1 PPIA RPLP0 TBP'.split(),
 'Microglia_markers':'AIF1 C1QA C1QB CX3CR1 P2RY12 TMEM119'.split(),
 'Astrocyte_markers':'AQP4 ALDH1L1 GFAP SLC1A3'.split(),
}
SINGLE='TYK2 JAK1 JAK2 JAK3 IFNAR1 IFNAR2 STAT1 STAT2 IRF9 IFNB1 TARDBP'.split()

def score(log, panel, minimum=4):
 x=log.reindex(columns=panel).dropna(axis=1,how='all')
 x=x.loc[:,(x.std()>0)&((x>x.min()).sum()>=minimum)]
 z=((x-x.mean())/x.std()).mean(axis=1)
 return (z-z.mean())/z.std(),list(x)

def fit(data, outcome, predictors, term, labels):
 m=smf.ols(f'{outcome} ~ {predictors}',data=data).fit(cov_type='HC3',use_t=True)
 if np.linalg.matrix_rank(m.model.exog)<m.model.exog.shape[1] or m.df_resid<4:
  return {}
 lo,hi=m.conf_int().loc[term]
 return dict(**labels,endpoint=outcome,n=int(m.nobs),beta=m.params[term],lo=lo,hi=hi,p=m.pvalues[term])
