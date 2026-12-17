from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from itertools import combinations
D=Path('/app/analysis/data'); OUT=D.parent

def matrix(gse):
    return pd.read_table(D/f'{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz', index_col=0)
G498=matrix('GSE236498'); G499=matrix('GSE236499'); G497=matrix('GSE236497')
experiments={'MCF7_RBKO_vs_WT':G498.iloc[:,:6], 'T47D_RBKO_vs_WT':G498.iloc[:,6:], 'MCF7_siPRMT5_vs_siNG':G499.iloc[:,:6], 'T47D_siPRMT5_vs_siNG':G499.iloc[:,6:], 'MCF7_pem_vs_DMSO':G497}
features={2099:'ESR1',5925:'RB1',10419:'PRMT5',79084:'WDR77',2521:'FUS',1870:'E2F2',1869:'E2F1',4171:'MCM2',983:'CDK1',10000:'AKT3',3958:'LGALS3',4194:'MDM4',3838:'KPNA2',890:'CCNA2',5111:'PCNA',4609:'MYC'}
Y={}; E={}; G={}
for name,C in experiments.items():
 x=C.to_numpy(dtype=float); pos=x.min(axis=1)>0
 geom=np.exp(np.log(x[pos]).mean(axis=1))
 sf=np.median(x[pos]/geom[:,None],axis=0); sf/=np.exp(np.log(sf).mean())
 n=x/sf; use=(x>=10).sum(axis=1)>=3
 y=np.log2(n[use]+0.5); y=pd.DataFrame(y,index=C.index[use],columns=C.columns)
 a,b=y.iloc[:,:3],y.iloc[:,3:]; e=b.mean(axis=1)-a.mean(axis=1)
 t,p=stats.ttest_ind(b,a,axis=1,equal_var=False); p=np.nan_to_num(p,nan=1)
 o=pd.DataFrame({'delta_log2':e,'t':t,'p_welch':p,'q_BH':multipletests(p,method='fdr_bh')[1], 'avg_norm_counts':n[use].mean(axis=1)},index=y.index)
 Y[name]=y;E[name]=o;G[name]=C
 o.to_csv(OUT/(name+'.csv'),float_format='%.7g')
 print('\n'+name, 'samples',','.join(C.columns),'retained',use.sum(),'size-factor',np.round(sf,3), 'unique gene IDs', C.index.is_unique, 'q<.05',(o.q_BH<0.05).sum())
 print('gene delta_log2 p_welch q_BH normalized_counts (control then perturbation)')
 for g,s in features.items():
    if g in o.index:
       k=C.index.get_loc(g); print(s,round(o.loc[g,'delta_log2'],3),round(o.loc[g,'p_welch'],5),round(o.loc[g,'q_BH'],5), n[k].round(1).tolist())
for drug,other in [('MCF7_pem_vs_DMSO','MCF7_siPRMT5_vs_siNG'),('MCF7_pem_vs_DMSO','T47D_siPRMT5_vs_siNG'),('MCF7_siPRMT5_vs_siNG','T47D_siPRMT5_vs_siNG'),('MCF7_RBKO_vs_WT','T47D_RBKO_vs_WT')]:
 ids=Y[drug].index.intersection(Y[other].index); y=Y[other].loc[ids].to_numpy(); x=E[drug].loc[ids,'delta_log2'].to_numpy();
 z=E[other].loc[ids,'delta_log2'].to_numpy(); keep=np.abs(x)>=1
 fit=lambda w:float(stats.spearmanr(x,w).statistic)
 perm=[]
 for t in combinations(range(6),3):
    c=list(set(range(6))-set(t)); w=y[:,t].mean(axis=1)-y[:,c].mean(axis=1); perm.append(fit(w))
 obs=fit(z)
 print('\nConcordance',drug,other,'shared genes',len(ids),'rho',round(obs,4),'exact one-sided p',round(float(np.mean(np.array(perm)>=obs-1e-10)),4),'permutations',len(perm),'n_abs2fold_first',int(keep.sum()),'sign agreement',round(float(np.mean(np.sign(x[keep])==np.sign(z[keep]))),4))
