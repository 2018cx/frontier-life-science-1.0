import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy import sparse
from pathlib import Path
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
import statsmodels.formula.api as smf
OUT=Path('/app/analysis/out')
sub=sc.read_h5ad(OUT/'tau_subset_clustered.h5ad')
hvg=sub.var['highly_variable'].values
svd=TruncatedSVD(n_components=35,random_state=17)
Z=svd.fit_transform(sub.X[:,hvg].toarray())
mapcl={'0':'oligodendrocyte','2':'oligodendrocyte','1':'excitatory_neuron','4':'excitatory_neuron','5':'excitatory_neuron','8':'excitatory_neuron','11':'excitatory_neuron','12':'excitatory_neuron','15':'excitatory_neuron','16':'excitatory_neuron','18':'excitatory_neuron','6':'inhibitory_neuron','9':'inhibitory_neuron','14':'inhibitory_neuron','3':'astrocyte','13':'astrocyte','7':'OPC','10':'microglia','17':'vascular'}
y=np.array([mapcl[x] for x in sub.obs.cluster.astype(str)])
clf=LogisticRegression(C=1.0,max_iter=1000,random_state=17).fit(Z,y)
print('subset training accuracy',clf.score(Z,y))
# Assign all nuclei in chunks using the same normalized-HVG projection.
X=sparse.load_npz(OUT/'tau_counts_cells_x_genes.npz')
obs=pd.read_csv(OUT/'tau_obs.csv',index_col=0)
genes=pd.read_csv(OUT/'tau_genes.csv')['gene'].astype(str).values
pred=np.empty(len(obs),dtype=object); prob=np.empty(len(obs))
rowtot=np.asarray(X.sum(axis=1)).ravel()
for a in range(0,len(obs),5000):
    b=min(a+5000,len(obs)); D=X[a:b][:,hvg].toarray().astype(float)
    D*=1e4/rowtot[a:b,None]; np.log1p(D,out=D)
    zz=svd.transform(D); pred[a:b]=clf.predict(zz); prob[a:b]=clf.predict_proba(zz).max(1)
obs['celltype']=pred; obs['class_prob']=prob
obs.to_csv(OUT/'tau_obs_labeled.csv')
print('\nAll-cell assignments and confidence')
print(obs.groupby('celltype').agg(n=('sample','size'),median_prob=('class_prob','median')).sort_values('n',ascending=False).to_string())
print('\nCell composition by Braak (mean fraction across donor-region samples)')
ct=pd.crosstab([obs.donor,obs.region,obs.braak],obs.celltype,normalize='index').reset_index()
cols=[c for c in ct.columns if c not in ['donor','region','braak']]
print(ct.groupby('braak')[cols].mean().round(3).to_string())
# Pseudobulk each donor x region x cell type from raw counts.
gi=pd.read_csv(OUT/'tau_genes.csv')['gene'].astype(str).values
def gi_of(g): return np.where(gi==g)[0]
def pseudobulk(groupcols, celltypes=None):
    d=obs.copy();
    if celltypes is not None: d=d[d.celltype.isin(celltypes)]
    keys=d[groupcols].astype(str).agg('|'.join,axis=1).values
    uniq,inv=np.unique(keys,return_inverse=True)
    G=sparse.csr_matrix((np.ones(len(d)),(inv,np.arange(len(d)))),shape=(len(uniq),len(d)))
    S=G@X[d.index.get_indexer(d.index)] if False else None
    # rows of X already aligned to obs index; use positional indices of d
    pos=obs.index.get_indexer(d.index); S=G@X[pos]
    cnt=np.asarray((S>0).sum(axis=0)).ravel() # unused
    # Metadata from the first nucleus in each group.
    first=[]
    for k in uniq:
        j=np.where(keys==k)[0][0]; first.append(d.iloc[j][groupcols].to_dict())
    md=pd.DataFrame(first); md['n_nuclei']=np.asarray(G.sum(axis=1)).ravel(); md['total_counts']=np.asarray(S.sum(axis=1)).ravel()
    return S,md
def add_gene_features(S,md,features):
    den=md.total_counts.values
    for name,gs in features.items():
        inds=[]
        for g in gs:
            ix=gi_of(g)
            if len(ix): inds.append(ix[0])
        if not inds: continue
        vals=np.asarray(S[:,inds].sum(axis=1)).ravel() if len(inds)>1 else np.asarray(S[:,inds[0]].toarray()).ravel()
        md[name]=np.log2(vals/den*1e6+0.1)
    return md
features={
'MAPT':['MAPT'],
'neuron_identity':['SLC17A7','CAMK2A','SATB2','GRIN1','SLC30A3','NEUROD6','SYN1','SNAP25','MAP2','TUBB3'],
'neuronal_stress':['HSPA1A','HSPB1','ATF3','DDIT3','HSP90AA1','SOD1']}
allrows=[]
for cell in ['excitatory_neuron','inhibitory_neuron','oligodendrocyte','astrocyte']:
    S,md=pseudobulk(['donor','region','braak'],celltypes=[cell]); md=add_gene_features(S,md,features); md['celltype']=cell
    # require >=20 nuclei; mixed model random donor intercept, Braak slope per stage, region fixed.
    md=md[md.n_nuclei>=20].copy()
    for f in ['MAPT','neuron_identity','neuronal_stress']:
        m=smf.mixedlm(f'{f} ~ braak + C(region)',md,groups=md.donor).fit(reml=True)
        ci=m.conf_int().loc['braak']
        allrows.append({'celltype':cell,'feature':f,'n_groups':len(md),'n_donors':md.donor.nunique(),'slope_per_braak_stage':m.params['braak'],'se':m.bse['braak'],'p':m.pvalues['braak'],'lo95':ci[0],'hi95':ci[1]})
res=pd.DataFrame(allrows); res.to_csv(OUT/'tau_pseudobulk_mixed_models.csv',index=False)
print('\nDonor-region pseudobulk mixed models (Braak stage slope, log2 CPM)')
print(res.round(4).to_string(index=False))
# Stage-specific summaries for MAPT in excitatory neurons, unadjusted descriptive.
S,md=pseudobulk(['donor','region','braak'],celltypes=['excitatory_neuron']); md=add_gene_features(S,md,features); md=md[md.n_nuclei>=20]
print('\nExcitatory-neuron MAPT pseudobulk by Braak')
print(md.groupby('braak').MAPT.agg(['count','mean','median']).round(3).to_string())
print('\nMAPT index',gi_of('MAPT').tolist(),'MAPT duplicate?', (gi=='MAPT').sum())
