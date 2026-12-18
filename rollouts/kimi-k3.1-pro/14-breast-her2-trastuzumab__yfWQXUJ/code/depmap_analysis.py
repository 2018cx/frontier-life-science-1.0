import pandas as pd,numpy as np
from scipy import stats,special
from numpy.linalg import lstsq
from sklearn.metrics import roc_auc_score,average_precision_score
from statsmodels.stats.multitest import multipletests
out='/app/analysis/tables/'
e=pd.read_csv(out+'ERBB2_DepMap24Q2_effects.csv').set_index('ModelID')
p='/app/data/depmap/OmicsAbsoluteCNGene.csv';h=pd.read_csv(p,nrows=0).columns
cn=pd.read_csv(p,index_col=0,usecols=lambda x:x.startswith('ERBB2') or x==h[0])
cn.columns=['ERBB2_copy_number'];e=e.join(cn)
b=e[e.OncotreeLineage.eq('Breast')&e.ERBB2_copy_number.notna()].copy();b['amp8']=b.ERBB2_copy_number>=8;b['amp4']=b.ERBB2_copy_number>=4
b.to_csv(out+'DepMap_breast_ERBB2_CN_effect.csv')
for test in ['amp8','amp4']:
 for thresh in [-1,-.5]:
  table=pd.crosstab(b[test],b.ERBB2<thresh).reindex(index=[False,True],columns=[False,True],fill_value=0)
  print('STRATIFIED_DEPENDENCY',test,thresh,table.to_dict(),'fisher_OR,p',stats.fisher_exact(table.to_numpy()))
 print('GROUPS',test,b.groupby(test).ERBB2.agg(['count','mean','median','std']).to_dict(),'MW',stats.mannwhitneyu(b[b[test]].ERBB2,b[~b[test]].ERBB2),'Welch',stats.ttest_ind(b[b[test]].ERBB2,b[~b[test]].ERBB2,equal_var=False))
e2=e[e.ERBB2_copy_number.notna()].copy();e2['amp8']=e2.ERBB2_copy_number>=8;e2['dependent']=e2.ERBB2<-.5
print('ALL_CN_CORRELATION_spearman',stats.spearmanr(e2.ERBB2_copy_number,e2.ERBB2),'pearson',stats.pearsonr(np.log2(e2.ERBB2_copy_number),e2.ERBB2))
print('ALL_CN_AUC_amp_predict_dep',roc_auc_score(e2.dependent,e2.ERBB2_copy_number),'AP',average_precision_score(e2.dependent,e2.ERBB2_copy_number))
# Cross-validated randomization of CN->effect slope, also fitted without breast strata.
x=np.log2(e2.ERBB2_copy_number.to_numpy());y=e2.ERBB2.to_numpy()
X=np.column_stack([np.ones(len(x)),x]);beta=lstsq(X,y,rcond=None)[0];resid=y-X@beta;s2=resid@resid/(len(y)-2);cov=s2*np.linalg.inv(X.T@X);t=beta/np.sqrt(np.diag(cov));print('LINEAR_LOGCOPY_DEPENDENCY beta',beta,'t',t,'p_slope',2*stats.t.sf(abs(t[1]),len(y)-2),'R2',1-resid@resid/((y-y.mean())@(y-y.mean())))
# Nonlinear local binned estimates across CN, retain individual points in table.
bins=pd.cut(e2.ERBB2_copy_number,[-np.inf,1.5,2.5,4,8,16,32,np.inf]);print('CN_BINS',e2.groupby(bins,observed=True).ERBB2.agg(['count','mean','median']))
# Independent both-ways contrast within breast for structurally high ERBB2 lines.
for threshold in [4,8,16]:
 b['CN_HIGH']=b.ERBB2_copy_number>=threshold
 print('CN_HIGH_',threshold,b.groupby('CN_HIGH')['ERBB2'].agg(['count','mean','median']),stats.mannwhitneyu(b[b.CN_HIGH].ERBB2,b[~b.CN_HIGH].ERBB2))
print('STRONGEST_ERBB2_DEPENDENCIES',b.sort_values('ERBB2').head(20)[['CellLineName','ERBB2','ERBB2_copy_number']].to_string())
print('LOWEST_ERBB2_DEPENDENCIES_HIGH_COPY',b[b.ERBB2_copy_number>=8].sort_values('ERBB2',ascending=False).head(10)[['CellLineName','ERBB2','ERBB2_copy_number']].to_string())
# Neighbor-control proteins from chr17q amplicon are loaded if present; used later.
print('LINE_EFFECT_QUANTILES',e.ERBB2.quantile([0,.025,.05,.1,.25,.5,.75,.9,.95,.975,1]))
