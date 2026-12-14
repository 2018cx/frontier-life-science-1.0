import os, json
import numpy as np, pandas as pd
from scipy.stats import ttest_ind, mannwhitneyu
import statsmodels.api as sm
D='/app/analysis/bulk'; OUT='/app/analysis/output'
ensg2sym=dict(l.rstrip('\n').split('\t') for l in open('/app/analysis/link1_data/ensg_symbol.tsv'))
meta={**{f'ERR1021168{i}':'normal' for i in range(1,7)}, **{f'ERR1021168{i}':'OA' for i in range(7,10)}, 'ERR10211690':'OA','ERR10211691':'OA','ERR10211692':'OA'}
tpm={}; est={}
for run in meta:
    a=pd.read_csv(f'{D}/{run}/abundance.tsv', sep='\t', index_col=0)
    a.index=[h.split('|')[1] for h in a.index]
    tpm[run]=a['tpm'].groupby(level=0).sum()
    est[run]=a['est_counts'].groupby(level=0).sum()
tpm=pd.DataFrame(tpm); est=pd.DataFrame(est)
tpm['symbol']=[ensg2sym.get(g,g) for g in tpm.index]
cond=pd.Series(meta)
normal=[r for r in cond.index if cond[r]=='normal']; oa=[r for r in cond.index if cond[r]=='OA']
logt=np.log2(tpm[normal+oa].drop(columns=['symbol'], errors='ignore')+0.5)
res=[]
for g in logt.index:
    a=logt.loc[g,oa]; b=logt.loc[g,normal]
    t,p=ttest_ind(a,b,equal_var=False)
    u,pu=mannwhitneyu(a,b,alternative='two-sided')
    res.append({'ensg':g,'symbol':ensg2sym.get(g,g),'mean_log2tpm_OA':a.mean(),'mean_log2tpm_normal':b.mean(),
                'log2FC':a.mean()-b.mean(),'welch_p':p,'mwu_p':pu,
                'mean_tpm_OA':tpm.loc[g,oa].mean(),'mean_tpm_normal':tpm.loc[g,normal].mean()})
res=pd.DataFrame(res).sort_values('welch_p')
res.to_csv(f'{OUT}/bulk_de_all.csv', index=False)
ctss='ENSG00000163131.12'
counts=est.loc[:,normal+oa].fillna(0)
lib=counts.sum(axis=0)
y=counts.loc[ctss].values
X=pd.DataFrame({'intercept':1.0,'OA':[1.0 if cond[r]=='OA' else 0.0 for r in normal+oa]})
off=np.log(lib.values)
try:
    model=sm.NegativeBinomial(y, X, offset=off).fit(disp=0, maxiter=200)
    nb={'coef_OA_logRR':float(model.params['OA']),'p':float(model.pvalues['OA']),'converged':bool(model.mle_retvals['converged'])}
except Exception as e:
    nb={'error':str(e)}
out={'CTSS_row':res[res.symbol=='CTSS'].iloc[0].to_dict(),'NB_GLM':nb,
     'library_sizes':{k:float(v) for k,v in lib.items()},'n_normal':len(normal),'n_oa':len(oa)}
json.dump(out, open(f'{OUT}/bulk_ctss.json','w'), indent=2)
print(res[res.symbol=='CTSS'].to_string())
print(json.dumps(nb, indent=1))
r=res.reset_index(drop=True); print('CTSS rank by welch_p:', int(r.index[r.symbol=="CTSS"][0])+1, 'of', len(r))
