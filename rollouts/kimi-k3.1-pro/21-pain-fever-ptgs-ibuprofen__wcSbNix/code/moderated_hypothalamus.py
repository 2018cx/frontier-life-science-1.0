import gzip,csv,numpy as np,pandas as pd
from scipy.stats import f as f_dist,t as t_dist
from scipy.optimize import minimize
B='/app'
rows=[]
with gzip.open(B+'/data/raw/GSE34673_series_matrix.txt.gz','rt') as h:
 meta={};table=False;ids=[]
 for line in h:
  if line.startswith('!series_matrix_table_begin'):table=True;ids=next(csv.reader([next(h)],delimiter='\t'))[1:];continue
  if not table and line.startswith('!Sample_title'):
   titles=next(csv.reader([line],delimiter='\t'))[1:]
   wt_s=[ids[i] for i,t in enumerate(titles) if ' WT SALINE' in t];wt_l=[ids[i] for i,t in enumerate(titles) if ' WT LPS' in t]
  if table and not line.startswith('!'):
   z=next(csv.reader([line],delimiter='\t'));rows.append([z[0]]+[float(v) for v in z[1:]])
cols=['probe']+ids;data=pd.DataFrame(rows,columns=cols)
# Moderated t (Smyth 2004/2005): inverse-chi-square empirical prior estimated from observed between-probe residual variances.
res=np.concatenate([data[wt_s].sub(data[wt_s].mean(axis=1),axis=0).to_numpy().ravel(),data[wt_l].sub(data[wt_l].mean(axis=1),axis=0).to_numpy().ravel()])
ss=np.sum(res**2,axis=1)
mean_var=np.mean(ss/9)
# Fit both d0 and median within-probe scale to the distribution of variances; draw MLE in transformed variance space.
# independent s_g^2 ~(s0^2 InvChi^2(v)), mixed mean-normalization E(sigma^2) = s0^2 d0/(d0-2).
def fit_inverse_chi(x):
 x=np.maximum(x,np.percentile(x,1)/100)
 # robust trimmed center avoids setting saturated array outliers as target center.
 loc=np.log(np.median(x));
 def nll(par):
  nu=np.exp(par[0]);scale=np.exp(par[1])
  # f(x)=(nu/2)*(log(nu/2)-lgamma(nu/2)) - (nu/2)*log=log transformed InvChi(^2 vars)
  from scipy.special import gammaln
  logpdf=(nu/2)*np.log(nu/2)-gammaln(nu/2)+(nu/2)*scale-(nu/2+1)*np.log(x)-np.exp(scale)/x
  return -np.mean(logpdf)
 res=minimize(nll,[np.log(5), np.log(np.mean(x)*.7)],method='Nelder-Mead')
 return np.exp(res.x[0]),np.exp(res.x[1]),res.fun
prior=fit_inverse_chi(ss/9)
print('prior_inv_chisq_df_regression_change',prior,'df residual',9,'n probes',len(data),'median variance',np.median(ss/9),'mean variance',mean_var)
checked=[]
for gene,probe in [('Ptgs1','10471721'),('Ptgs2','10350516')]:
 row=data[data.probe==probe].iloc[0]
 if row.empty:raise Exception('no probe')
 control=row[wt_s].astype(float).values;test=row[wt_l].astype(float).values
 sg=(np.sum((control-control.mean())**2)+np.sum((test-test.mean())**2))/9
 nu,scale,lik=prior
 sg=(np.sum((control-control.mean())**2)+np.sum((test-test.mean())**2))/9 if False else sg
 moderated=np.sqrt((9*sg+nu*np.exp(scale))/(9+nu))
 se=moderated*np.sqrt(1/len(control)+1/len(test))
 delta=test.mean()-control.mean();stat=delta/se
 p=2*t_dist.sf(np.abs(stat),9+nu)
 checked.append({'gene':gene,'probe':probe,'effect_log2':delta,'fold':2**delta,'residual_sg2':sg,'empirical_prior_df':nu,'empirical_prior_scale_exp':scale,'moderated_se':se,'moderated_t':stat,'moderated_p':p,'bonferroni_two_target_p':min(p*2,1),'welch_unmoderated_p':float(pd.read_csv(B+'/analysis/tables/GSE34673_contrasts.csv').query(f'gene == "{gene}" and genotype == "WT"').welch_p.iloc[0])})
out=pd.DataFrame(checked);out.to_csv(B+'/analysis/tables/GSE34673_WT_moderated_contrast.csv',index=False)
print(out.to_string(index=False))
