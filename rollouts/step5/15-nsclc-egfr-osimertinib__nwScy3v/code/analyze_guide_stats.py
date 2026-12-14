import pandas as pd,numpy as np,json
from scipy import stats
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
O='/app/analysis/tables/'
s=pd.read_csv(O+'avana_egfr_model_summary.csv',index_col=0)
cohort=pd.read_csv(O+'depmap24q4_luad_cohort.csv',index_col=0)
s=s.join(cohort[['EGFR_expr','PC1','PC2','PC3','Sex']])
p=s[s.classic_mut|s.primary_WT].copy()
rng=np.random.default_rng(20261210)
a=p.loc[p.classic_mut,'median_EGFR_guide_LFC'].to_numpy();b=p.loc[p.primary_WT,'median_EGFR_guide_LFC'].to_numpy()
obs=np.median(a)-np.median(b);pool=np.r_[a,b];perm=[]
for i in range(20000):
 x=rng.permutation(pool);perm.append(np.median(x[:len(a)])-np.median(x[len(a):]))
boot=[]
for i in range(10000):boot.append(np.median(rng.choice(a,len(a)))-np.median(rng.choice(b,len(b))))
# Adjusted model uses PCs from the 24Q4 expression analysis.
p['log2_EGFR_CN']=np.log2(p.EGFR_CN.clip(lower=.05))
adj=p.dropna(subset=['EGFR_expr','EGFR_CN','PC1','PC2','PC3']).copy()
fit=smf.ols('median_EGFR_guide_LFC ~ classic_mut + EGFR_expr + log2_EGFR_CN + C(Sex) + PC1 + PC2 + PC3',data=adj).fit(cov_type='HC3')
ci=fit.conf_int().loc['classic_mut[T.True]']
rows=[]
def add(name,frame):
 aa=frame.loc[frame.classic_mut,'median_EGFR_guide_LFC'];bb=frame.loc[frame.primary_WT,'median_EGFR_guide_LFC']
 rows.append({'analysis':name,'n_mut':len(aa),'n_WT':len(bb),'median_mut':float(aa.median()),'median_WT':float(bb.median()),'difference':float(aa.median()-bb.median()),'dependency_auc':float(roc_auc_score(np.r_[np.ones(len(aa)),np.zeros(len(bb))],-np.r_[aa,bb])),'mut_ge_3_of_4_guides_depleted':int((frame.loc[frame.classic_mut,'n_guides_median_LFC_le_minus_0_5']>=3).sum()),'WT_ge_3_of_4_guides_depleted':int((frame.loc[frame.primary_WT,'n_guides_median_LFC_le_minus_0_5']>=3).sum())})
add('primary',p)
add('exclude_HCC827',p[p.index!='ACH-000012'])
add('exclude_NCI-H1975',p[p.index!='ACH-000587'])
add('exclude_NCI-H1666',p[p.index!='ACH-000448'])
add('exclude_HCC827_and_NCI-H1666',p[~p.index.isin(['ACH-000012','ACH-000448'])])
pd.DataFrame(rows).to_csv(O+'avana_egfr_sensitivity.csv',index=False)
summary={'n_mut':len(a),'n_WT':len(b),'median_mut':float(np.median(a)),'median_WT':float(np.median(b)),'median_difference':float(obs),'bootstrap_95CI':np.quantile(boot,[.025,.975]).tolist(),'permutation_p':float((1+np.sum(np.abs(perm)>=abs(obs)))/20001),'mannwhitney_p':float(stats.mannwhitneyu(a,b).pvalue),'dependency_auc':float(roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(b))],-np.r_[a,b])),'adjusted':{'n':len(adj),'coef':float(fit.params['classic_mut[T.True]']),'ci_low':float(ci[0]),'ci_high':float(ci[1]),'p':float(fit.pvalues['classic_mut[T.True]'])},'mutants_with_ge3_of_4_guides_depleted':int((p.loc[p.classic_mut,'n_guides_median_LFC_le_minus_0_5']>=3).sum()),'WT_with_ge3_of_4_guides_depleted':int((p.loc[p.primary_WT,'n_guides_median_LFC_le_minus_0_5']>=3).sum())}
json.dump(summary,open(O+'avana_egfr_primary_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2));print(pd.DataFrame(rows).to_string(index=False))
