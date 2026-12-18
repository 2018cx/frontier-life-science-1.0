import numpy as np,pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score,average_precision_score
from itertools import combinations
out='/app/analysis/tables/'
b=pd.read_csv(out+'DepMap_breast_ERBB2_CN_effect.csv').set_index('ModelID');rna=pd.read_csv(out+'DepMap_ERBB2_rna.csv').set_index('ModelID');b=b.join(rna)
print('ALL_BREAST_RNA_N',b.ERBB2_rna.notna().sum())
br=b[b.ERBB2_rna.notna()].copy();br['amp8']=br.ERBB2_copy_number>=8;br['dependency']=br.ERBB2<-.5;br['logCN']=np.log2(br.ERBB2_copy_number)
print('RNA_CN_spearman',stats.spearmanr(br.ERBB2_rna,br.ERBB2_copy_number),'RNA_EFFECT_spearman',stats.spearmanr(br.ERBB2_rna,br.ERBB2))
for x in ['ERBB2_copy_number','logCN','ERBB2_rna']:
 print('LINEAR_EFFECT',x,'r',stats.pearsonr(br[x],br.ERBB2),'spearman',stats.spearmanr(br[x],br.ERBB2),'AUC_dependency',roc_auc_score(br.dependency,br[x]),'AP_dependency',average_precision_score(br.dependency,br[x]))
# GA coord-free linear regression formulas for full and CN-adjusted effects.
for xs in [['ERBB2_rna'],['logCN'],['ERBB2_rna','logCN']]:
 X=np.column_stack([np.ones(len(br))]+[br[x].to_numpy() for x in xs]);y=br.ERBB2.to_numpy();beta=np.linalg.lstsq(X,y,rcond=None)[0];resid=y-X@beta;s2=resid@resid/(len(y)-len(xs)-1);cov=s2*np.linalg.inv(X.T@X);se=np.sqrt(np.diag(cov));p=2*stats.t.sf(abs(beta/se),len(y)-len(xs)-1);r2=1-(resid@resid)/np.sum((y-y.mean())**2);print('OLS',xs,'beta',beta,'p',p,'R2',r2,'N',len(br))
# Randomized beta test shrinking effects by CN splits.
rng=np.random.default_rng(10);yr=br.ERBB2.to_numpy();xr=br.ERBB2_rna.to_numpy();defb=lambda:np.linalg.lstsq(np.column_stack([np.ones(len(br)),xr]),yr,rcond=None)[0][1]
obs=defb();perm=[]
for _ in range(20000):
 ids=rng.permutation(len(br));perm.append(np.linalg.lstsq(np.column_stack([np.ones(len(br)),xr[ids]]),yr,rcond=None)[0][1])
print('RNA_PERMUTATION_P',np.mean(np.abs(perm)>=abs(obs)), 'obs_beta',obs)
print('RNA+CN_DATA',br[['CellLineName','ERBB2','ERBB2_rna','ERBB2_copy_number']].sort_values('ERBB2_rna',ascending=False).to_string())
