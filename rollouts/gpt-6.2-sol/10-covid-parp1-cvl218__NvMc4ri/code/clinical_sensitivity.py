from transcript import *
from scipy.stats import spearmanr
from scipy.stats import t
a='GSE157103'; m=soft(a).set_index('key');
xs=[('TPM',pd.read_csv(raw/(a+'_tpm.tsv.gz'),sep='\t',index_col=0).groupby(level=0).sum()),('counts',pd.read_csv(raw/(a+'_ec.tsv.gz'),sep='\t',index_col=0).groupby(level=0).sum())]
for name,x in xs:
 df=m.loc[x.columns].copy(); df['covid']=(df['disease state']=='COVID-19').astype(int); df['ICU']=df.icu.map({'yes':1,'no':0}); df['age']=pd.to_numeric(df['age (years)'],errors='coerce'); df['charlson']=pd.to_numeric(df['charlson score'],errors='coerce'); df['CRP']=np.log2(pd.to_numeric(df['crp (mg/l)'],errors='coerce')+1)
 scores,_=panel(np.log2(x+0.5) if name=='TPM' else lognorm(x),panels|comp_markers); df=df.join(scores)
 for g,label,subset,form in [('covid','case adjusted composition',df,'covid + ICU + age + C(sex) + charlson + neutrophils + T_cells + monocytes + B_cells'),('ICU','severity',df[df.covid==1],'ICU + age + C(sex)'),('ICU','severity adjusted composition',df[df.covid==1],'ICU + age + C(sex) + charlson + neutrophils + T_cells + monocytes + B_cells')]:
  fit=smf.ols('PARP1 ~ '+form,subset).fit(cov_type='HC3',use_t=True); print(name,label,int(fit.nobs),fit.params[g],*fit.conf_int().loc[g],fit.pvalues[g])
 covars='ICU + age + C(sex) + neutrophils + T_cells + monocytes + B_cells'; dd=df[df.covid==1][['PARP1','inflammation','IFN','CRP','ICU','age','sex','neutrophils','T_cells','monocytes','B_cells']]
 for dep in ['inflammation','IFN','CRP']:
  ds=dd.dropna(subset=[dep,'age']); aa=smf.ols('PARP1 ~ '+covars,ds).fit(); bb=smf.ols(dep+' ~ '+covars,ds).fit(); r=pearsonr(aa.resid,bb.resid).statistic; dof=bb.df_resid-1; pv=2*t.sf(abs(r)*np.sqrt(dof/(1-r*r)),dof); print(name,'partial corr PARP1 vs',dep,dof,len(ds),r,pv)
