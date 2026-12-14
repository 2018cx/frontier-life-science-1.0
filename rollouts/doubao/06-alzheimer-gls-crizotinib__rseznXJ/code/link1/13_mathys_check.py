import h5py, numpy as np, pandas as pd, scipy.stats as st
import statsmodels.formula.api as smf
pb=pd.read_csv('/app/analysis/link1/results/mathys_astro_pseudobulk.csv')
pd.set_option('display.width',200)
print(pb[['region','donor','braak','disease','GLS','f_GLS','GFAP','S100B','GLUL','SLC1A2']].sort_values(['region','braak']).to_string(index=False,float_format=lambda x:f'{x:.3f}'))
# batch effect check from raw obs
for fn,region in [('mathys_sfg_astro.h5ad','SFG'),('mathys_ec_astro.h5ad','EC')]:
    f=h5py.File('/app/data/raw/cellxgene/'+fn)
    def cat(name):
        g=f['obs/'+name]; cats=[x.decode() for x in g['categories'][:]]
        return pd.Categorical.from_codes(g['codes'][:],cats)
    o=pd.DataFrame({'batch':cat('SampleBatch'),'donor':cat('donor_id'),'braak':cat('BraakStage')})
    print('\n',region,'batch vs braak crosstab:')
    print(pd.crosstab(o['batch'],o['braak']))
# adjusted model on pooled pseudobulk
pb['braak_n']=pd.to_numeric(pb['braak'])
fit=smf.ols('GLS ~ braak_n + C(region)',data=pb).fit()
print('\nOLS GLS~Braak+region: coef=%.4f p=%.4g'%(fit.params['braak_n'],fit.pvalues['braak_n']))
# leave-one-donor-out stability of spearman within each region
for reg,g in pb.groupby('region'):
    rhos=[]
    for d in g.donor:
        gg=g[g.donor!=d]; r,_=st.spearmanr(gg.braak_n,gg.GLS); rhos.append(r)
    print(reg,'LOO Spearman range %.2f..%.2f'%(min(rhos),max(rhos)))
# binary effect sizes per region
for reg,g in pb.groupby('region'):
    a=g[g.disease=='Alzheimer disease'].GLS; b=g[g.disease=='normal'].GLS
    print(reg,'AD n=%d mean %.3f; normal n=%d mean %.3f; ratio %.2fx'%(len(a),a.mean(),len(b),b.mean(),a.mean()/b.mean()))
