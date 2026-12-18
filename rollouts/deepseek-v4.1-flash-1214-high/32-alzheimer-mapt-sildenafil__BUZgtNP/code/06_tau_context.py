import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import spearmanr,pearsonr
import statsmodels.formula.api as smf
OUT='/app/analysis/out/'
X=sparse.load_npz(OUT+'tau_counts_cells_x_genes.npz')
obs=pd.read_csv(OUT+'tau_obs_labeled.csv',index_col=0)
genes=pd.read_csv(OUT+'tau_genes.csv')['gene'].astype(str).values
# Donor-level excitatory neuron pseudobulk (regions summed), avoiding nucleus pseudoreplication.
d=obs[obs.celltype=='excitatory_neuron'].copy(); keys=d.donor.astype(str).values
uniq,inv=np.unique(keys,return_inverse=True); G=sparse.csr_matrix((np.ones(len(d)),(inv,np.arange(len(d)))),shape=(len(uniq),len(d)))
pos=obs.index.get_indexer(d.index); S=G@X[pos]; md=d.groupby('donor').first()[['braak']].loc[[int(x) for x in uniq]]
den=np.asarray(S.sum(1)).ravel(); cpm=S.multiply(1e6/den[:,None]).toarray(); lc=np.log2(cpm+0.1)
b=md.braak.values.astype(float); b0=b-b.mean(); slopes=(b0[:,None]*(lc-lc.mean(0))).sum(0)/(b0@b0)
expressed=cpm.mean(0)>=10; mapt=genes=='MAPT'
print('MAPT donor excitatory slope log2CPM per Braak stage',slopes[mapt][0])
print('Percentile of MAPT slope among',expressed.sum(),'expressed genes',100*np.mean(slopes[expressed]<=slopes[mapt][0]))
print('Negative-slope fraction',np.mean(slopes[expressed]<0))
# Exact permutation test across ten donors for donor-average MAPT vs Braak.
y=lc[:,mapt][:,0]; r=pearsonr(b,y)[0]; rng=np.random.default_rng(1); null=np.empty(9999)
for i in range(len(null)):
    bp=rng.permutation(b); null[i]=np.corrcoef(bp,y)[0,1]
print('MAPT donor correlation r',r,'permutation two-sided p',(1+np.sum(np.abs(null)>=abs(r)))/(len(null)+1))
# Mixed model for MAPT relative to neuronal identity in excitatory and inhibitory cells.
features={
'MAPT':['MAPT'],
'neuron_identity':['SLC17A7','CAMK2A','SATB2','GRIN1','SLC30A3','NEUROD6','SYN1','SNAP25','MAP2','TUBB3']}
for cell in ['excitatory_neuron','inhibitory_neuron']:
    dd=obs[obs.celltype==cell].copy(); keys=dd[['donor','region']].astype(str).agg('|'.join,axis=1).values
    un,iv=np.unique(keys,return_inverse=True); GG=sparse.csr_matrix((np.ones(len(dd)),(iv,np.arange(len(dd)))),shape=(len(un),len(dd)))
    SS=GG@X[obs.index.get_indexer(dd.index)]; first=[]
    for k in un:
        j=np.where(keys==k)[0][0]; first.append(dd.iloc[j][['donor','region','braak']].to_dict())
    mm=pd.DataFrame(first); mm['n']=np.asarray(GG.sum(1)).ravel(); mm=mm[mm.n>=20].copy(); den=np.asarray(SS.sum(1)).ravel()
    for f,gs in features.items():
        ix=[np.where(genes==g)[0][0] for g in gs if np.any(genes==g)]; vv=np.asarray(SS[:,ix].sum(1)).ravel(); mm[f]=np.log2(vv/den*1e6+0.1)
    mm['tau_minus_identity']=mm.MAPT-mm.neuron_identity
    m=smf.mixedlm('tau_minus_identity ~ braak + C(region)',mm,groups=mm.donor).fit(reml=True)
    print(cell,'MAPT minus identity slope per Braak',m.params['braak'],'se',m.bse['braak'],'p',m.pvalues['braak'])
