import h5py, numpy as np, pandas as pd, scipy.stats as st

targets=['GLS','GLS2','GFAP','VIM','AQP4','S100B','CD44','C3','SERPINA3','CLU','LCN2',
         'ALDH1L1','SLC1A2','SLC1A3','GLUL','GJA1','SNAP25','APOE','ACTB','GAPDH']
def cat(g):
    cats=[x.decode() if isinstance(x,bytes) else x for x in g['categories'][:]]
    return pd.Categorical.from_codes(g['codes'][:],categories=cats)
allres=[]
for fn,region in [('mathys_sfg_astro.h5ad','SFG'),('mathys_ec_astro.h5ad','EC')]:
    f=h5py.File('/app/data/raw/cellxgene/'+fn,'r')
    # gene names
    fn_g=f['var/feature_name']; cats=[x.decode() for x in fn_g['categories'][:]]
    names=np.array([cats[i] for i in fn_g['codes'][:]])
    idx={g:int(np.where(names==g)[0][0]) for g in targets if g in names}
    sel=np.array(sorted(idx.values())); colpos={c:i for i,c in enumerate(sel)}
    genes=[g for g,c in sorted(idx.items(), key=lambda kv: kv[1])]
    n=f['X/indptr'].shape[0]-1; indptr=f['X/indptr'][:]
    out=np.zeros((n,len(sel)),dtype=np.float32)
    B=4096
    for s in range(0,n,B):
        e=min(s+B,n); a,b=int(indptr[s]),int(indptr[e])
        ix=f['X/indices'][a:b]; da=f['X/data'][a:b]
        m=np.isin(ix,sel); ix,da=ix[m],da[m]
        rel=np.searchsorted(indptr[s:e+1],np.arange(a,b)[m],side='r')-1
        for c,v,r in zip(ix,da,rel): out[s+r,colpos[int(c)]]=v
    obs=pd.DataFrame({'donor':cat(f['obs/donor_id']),'braak':cat(f['obs/BraakStage']),
                      'disease':cat(f['obs/disease']),'sample':cat(f['obs/SampleID'])})
    E=pd.DataFrame(out,columns=genes)
    df=pd.concat([obs,E],axis=1); df['region']=region
    pb=df.groupby(['donor','braak','disease','region'],observed=True)[genes].mean().reset_index()
    fr=df.groupby('donor',observed=True)[genes].apply(lambda x:(x>0).mean()).reset_index()
    pb=pb.merge(fr.add_prefix('f_').rename(columns={'f_donor':'donor'}),on='donor')
    allres.append((df,pb))
    print('==',region,'cells',n,'donors',pb.donor.nunique())
    print(pb.groupby('braak',observed=True)['GLS'].agg(['mean','std','count']).round(4))
    r,p=st.spearmanr(pd.to_numeric(pb['braak']),pb['GLS']); print(f'GLS vs Braak Spearman rho={r:.3f} p={p:.3f}')
    a=pb[pb.disease=='Alzheimer disease']['GLS']; b=pb[pb.disease=='normal']['GLS']
    print('AD mean %.3f vs normal %.3f (Welch p=%.3f)'%(a.mean(),b.mean(),st.ttest_ind(a,b,equal_var=False).pvalue))
    fr_=pb['f_GLS']; r,p=st.spearmanr(pd.to_numeric(pb['braak']),fr_); print(f'GLS detection frac vs Braak rho={r:.3f} p={p:.3f}')
    co=[]
    for g in genes:
        if g=='GLS': continue
        r,p=st.spearmanr(pb['GLS'],pb[g]); co.append((g,r,p))
    print('GLS marker coexpr:', sorted([(g,round(r,2)) for g,r,_ in co],key=lambda x:-x[1])[:8])
# pooled
both=pd.concat([x[1] for x in allres])
both['braak_n']=pd.to_numeric(both['braak'])
r,p=st.spearmanr(both['braak_n'],both['GLS'])
print('\nPOOLED both regions: GLS vs Braak rho=%.3f p=%.3f n=%d donors'%(r,p,len(both)))
both.to_csv('/app/analysis/link1/results/mathys_astro_pseudobulk.csv',index=False)
