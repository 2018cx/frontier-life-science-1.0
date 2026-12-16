# Region-level and mixed-model analyses; region-matched pathology (AT8, Aβ, GFAP IHC, Iba1 IHC); cell-type adjustment
import pandas as pd, numpy as np, statsmodels.api as sm, statsmodels.formula.api as smf, warnings
from scipy import stats
warnings.filterwarnings('ignore')
L=pd.read_pickle('/app/data/raw/allen_logcpm.pkl'); s=pd.read_pickle('/app/data/raw/allen_samples.pkl'); s=s.loc[L.columns]
s['apo4']=(s.apo_e4_allele=='Y').astype(int); s['male']=(s.sex=='M').astype(int); s['tbi']=(s.ever_tbi_w_loc=='Y').astype(int)
s['age']=s.age.astype(str).map({'90-94':92,'95-99':97,'100+':100.5}).fillna(pd.to_numeric(s.age,errors='coerce'))
s['rin']=s.rna_integrity_number.fillna(s.rna_integrity_number.median())
def get(g):
    return (L.loc[g].reindex(s.index) if g in L.index else s[g]).values
genes=['GLS','GLS2','GLUL','SLC1A2','SLC1A3','GFAP','AQP4','MAPT','SYN1','RBFOX3','AIF1','MBP','ACTB','GAPDH','GRIN2B','GRIA1','SLC17A7','GAD1','GOT1','SLC38A1']
rows=[]
for reg in ['TCx','PCx','HIP','FWM']:
    m=(s.structure_acronym==reg).values
    for g in genes:
        y=get(g)[m]; b=s.braak.values[m]
        rho,pr=stats.spearmanr(y,b)
        X=sm.add_constant(np.column_stack([b,s.loc[m,['age','male','tbi','apo4']].values.astype(float)]))
        f=sm.OLS(y,X).fit()
        rows.append(dict(region=reg,gene=g,n=m.sum(),coef=f.params[1],lo=f.conf_int()[1,0],hi=f.conf_int()[1,1],p=f.pvalues[1],rho=rho,p_rho=pr,mean=np.mean(y)))
R=pd.DataFrame(rows); R.to_csv('/app/analysis/tables/allen_region_level_braak.csv',index=False)
pd.set_option('display.width',250)
print(R.pivot(index='gene',columns='region',values='coef').round(3).to_string())
print(R.pivot(index='gene',columns='region',values='p').round(3).to_string())
# mixed model across regions: random intercept per donor
def mm(g,extra='',data=s):
    f=f'{g} ~ braak + C(structure_acronym) + age + male + tbi + apo4 + rin'+extra
    m=smf.mixedlm(f,data.assign(**{g:get(g)}),groups=data.donor_id).fit(reml=True)
    return dict(gene=g,model=extra.strip(' +') or 'base',coef=m.params['braak'],lo=m.conf_int().loc['braak',0],hi=m.conf_int().loc['braak',1],p=m.pvalues['braak'])
rows=[mm(g) for g in genes]+[mm(g,extra=' + astro') for g in ['GLS','GFAP','MAPT']]+[mm(g,extra=' + reactivity') for g in ['GLS','GFAP']]+[mm(g,extra=' + neuron') for g in ['GLS','GFAP','MAPT']]+[mm(g,extra=' + microglia') for g in ['GLS','GFAP']]+[mm(g,extra=' + oligo') for g in ['GLS']]+[mm(g,extra=' + astro + neuron + microglia + oligo + endo + opc') for g in ['GLS','GFAP','MAPT']]
M=pd.DataFrame(rows); print(M.round(4).to_string()); M.to_csv('/app/analysis/tables/allen_mixed_models_braak.csv',index=False)
# region-matched pathology measures (IHC % area) as predictors, mixed model with donor random intercept
rows=[]
for g in ['GLS','GFAP','MAPT','AQP4','SLC1A2','AIF1']:
    for ph in ['ihc_at8','ihc_a_beta','ihc_gfap_ffpe','ihc_iba1_ffpe']:
        dat=s.assign(**{g:get(g)}).dropna(subset=[ph])
        f=f'{g} ~ {ph} + braak + C(structure_acronym) + age + male + tbi + apo4 + rin'
        m=smf.mixedlm(f,dat,groups=dat.donor_id).fit(reml=True)
        f2=f'{g} ~ {ph} + C(structure_acronym) + age + male + tbi + apo4 + rin'
        m2=smf.mixedlm(f2,dat,groups=dat.donor_id).fit(reml=True)
        rows.append(dict(gene=g,pathology=ph,n=len(dat),coef_ph_adj_braak=m.params[ph],p_ph_adj_braak=m.pvalues[ph],coef_ph=m2.params[ph],p_ph=m2.pvalues[ph],coef_braak_adj_ph=m.params['braak'],p_braak_adj_ph=m.pvalues['braak']))
P=pd.DataFrame(rows); print(P.round(4).to_string()); P.to_csv('/app/analysis/tables/allen_pathology_models.csv',index=False)
# GLS vs cell scores and glutamate handling genes, controlling region + covariates (donor-clustered OLS)
def part(g1,g2):
    dat=s.assign(y=get(g1),x=get(g2))
    m=smf.mixedlm(f'y ~ x + C(structure_acronym) + age + male + tbi + apo4 + rin',dat.dropna(),groups=dat.dropna().donor_id).fit(reml=True)
    covs=' '.join('+ '+c for c in ['astro','reactivity','neuron','microglia','oligo','endo','opc'] if c!=g2)
    m2=smf.mixedlm(f'y ~ x + C(structure_acronym) + age + male + tbi + apo4 + rin '+covs,dat.dropna(),groups=dat.dropna().donor_id).fit(reml=True)
    return dict(partner=g2,n=len(dat.dropna()),beta=m.params['x'],p=m.pvalues['x'],beta_adj_cell=m2.params['x'],p_adj_cell=m2.pvalues['x'],rho=stats.spearmanr(dat.y,dat.x)[0])
rows=[part('GLS',x) for x in ['astro','reactivity','neuron','microglia','oligo','endo','opc','GFAP','AQP4','SLC1A2','SLC1A3','GLUL','GLS2','GRIN2B','GRIA1','GAD1','SLC17A7','MAPT','ihc_gfap_ffpe','ihc_at8']]
C=pd.DataFrame(rows); print(C.round(4).to_string()); C.to_csv('/app/analysis/tables/allen_GLS_partners.csv',index=False)
# stratified: GLS by Braak group and dementia status (donor-level mean)
d=s.groupby('donor_id').agg(braak=('braak','first'),dem=('act_demented','first'))
d['GLS']=pd.Series(get('GLS'),index=s.index).groupby(s.donor_id).mean(); d['GFAP']=pd.Series(get('GFAP'),index=s.index).groupby(s.donor_id).mean()
d['braak_grp']=pd.cut(d.braak,[-1,2,4,6],labels=['0-2','3-4','5-6'])
print(d.groupby('braak_grp',observed=True)[['GLS','GFAP']].agg(['mean','count']).round(3))
print(d.groupby('dem')[['GLS','GFAP','braak']].agg(['mean','count']).round(3))
print(stats.mannwhitneyu(d.loc[d.dem=='Dementia','GLS'],d.loc[d.dem=='No Dementia','GLS']))
d.to_csv('/app/analysis/tables/allen_donor_GLS_by_group.csv')
