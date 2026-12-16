# Allen cohort: GLS vs Braak stage, pathology, cell composition. Donor-level + region-level + mixed models.
import pandas as pd, numpy as np, statsmodels.api as sm, statsmodels.formula.api as smf, warnings
from scipy import stats
warnings.filterwarnings('ignore')
rng=np.random.default_rng(20261214)
L=pd.read_pickle('/app/data/raw/allen_logcpm.pkl'); s=pd.read_pickle('/app/data/raw/allen_samples.pkl')
s=s.loc[L.columns]; s['apo4']=(s.apo_e4_allele=='Y').astype(int)
s['age']=s.age.astype(str).map({'90-94':92,'95-99':97,'100+':100.5}).fillna(pd.to_numeric(s.age,errors='coerce'))
s['male']=(s.sex=='M').astype(int); s['tbi']=(s.ever_tbi_w_loc=='Y').astype(int)
s['rin']=s.rna_integrity_number.fillna(s.rna_integrity_number.median())
# donor-level pseudobulk
d=s.groupby('donor_id')[['braak','cerad','age','male','tbi','apo4','act_demented','nincds_arda_diagnosis','nia_reagan']].first()
for c in ['neuron','astro','reactivity','microglia','oligo','endo','opc']: d[c]=s.groupby('donor_id')[c].mean()
D=pd.DataFrame({g:L.loc[g].groupby(s.donor_id).mean() for g in L.index}).T  # genes x donors
D=D[d.index]
out={}
def perm_p(x,y,cov,n=10000):
    # permutation of Braak labels (covariates fixed): OLS t for permuted y
    X=np.column_stack([np.ones(len(y)),cov]); 
    def t(yy):
        b=np.linalg.lstsq(np.column_stack([X,y[:,None]]),x,rcond=None)[0][-1]; return b
    obs=t(y)
    # regress x on covariates once: permute residual of x (Freedman-Lane)
    rx=x-X@np.linalg.lstsq(X,x,rcond=None)[0]
    cnt=0; bs=[]
    for _ in range(n):
        xp=X@np.linalg.lstsq(X,x,rcond=None)[0]+rng.permutation(rx)
        # partial: residualize xp on covariates equals permuted rx
        b=np.dot(rx_perm:=rng.permutation(rx), y-X@np.linalg.lstsq(X,y,rcond=None)[0])/np.dot(rx_perm,rx_perm)
        bs.append(b)
    bs=np.array(bs); return obs,(np.abs(bs)>=abs(obs)).mean(), np.percentile(bs,[2.5,97.5])
def donor_test(g,covcols=('age','male','tbi','apo4'),n=2000):
    y=D.loc[g].values; cov=d[list(covcols)].values.astype(float)
    X=sm.add_constant(np.column_stack([d.braak.values,cov]))
    m=sm.OLS(y,X).fit(); rho=stats.spearmanr(y,d.braak)
    # Freedman-Lane permutation
    Xc=sm.add_constant(cov); rx=d.braak.values-Xc@np.linalg.lstsq(Xc,d.braak.values,rcond=None)[0]; ry=y-Xc@np.linalg.lstsq(Xc,y,rcond=None)[0]
    obs=np.dot(rx,ry)/np.dot(rx,rx); bs=np.array([np.dot(rx,np.random.default_rng(i).permutation(ry))/np.dot(rx,rx) for i in range(n)])
    return dict(gene=g,coef_per_braak=m.params[1],ci_lo=m.conf_int()[1,0],ci_hi=m.conf_int()[1,1],p_ols=m.pvalues[1],p_perm=(np.abs(bs)>=abs(obs)).mean(),rho=rho[0],p_rho=rho[1],n=len(y))
rows=[donor_test(g) for g in ['GLS','GLS2','GLUL','GLUD1','GLUD2','SLC1A2','SLC1A3','SLC38A1','SLC38A2','GAD1','GAD2','GOT1','GOT2','GFAP','AQP4','MAPT','SYN1','RBFOX3','SLC17A7','GRIN2B','GRIA1','AIF1','MBP','ACTB','GAPDH','PPIA','TUBB','RPLP0','HPRT1','APP']]
R=pd.DataFrame(rows); print(R.round(4).to_string()); R.to_csv('/app/analysis/tables/allen_donor_level_tests.csv',index=False)
# genome-wide percentile of GLS Braak coefficient (donor-level OLS with same covariates)
cov=sm.add_constant(np.column_stack([d.braak.values,d[['age','male','tbi','apo4']].values.astype(float)]))
B=np.linalg.lstsq(cov,D.values.T,rcond=None)[0]; resid=D.values.T-cov@B; s2=(resid**2).sum(0)/(len(d)-cov.shape[1]); se=np.sqrt(s2*np.linalg.pinv(cov.T@cov)[1,1]); t=B[1]/se
p=2*stats.t.sf(np.abs(t),len(d)-cov.shape[1]); from statsmodels.stats.multitest import multipletests
q=multipletests(p,method='fdr_bh')[1]
gw=pd.DataFrame({'gene':D.index,'beta':B[1],'t':t,'p':p,'q':q}).set_index('gene').sort_values('beta')
gw['rank_abs']=gw.t.abs().rank(ascending=False)
print('GLS genome-wide:',gw.loc['GLS'].round(4).to_dict(), 'of',len(gw),'genes; percentile of |t|:',100*(1-(gw.loc['GLS','rank_abs']-1)/len(gw)))
print('significant genes (q<0.05):',(gw.q<0.05).sum(),' up:',((gw.q<0.05)&(gw.beta>0)).sum(),' down:',((gw.q<0.05)&(gw.beta<0)).sum())
gw.to_csv('/app/analysis/tables/allen_genome_wide_braak_donor_level.csv')
print(gw.sort_values('t').head(8).round(3).to_string()); print(gw.sort_values('t').tail(8).round(3).to_string())
