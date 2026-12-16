import anndata as ad,pandas as pd,numpy as np,itertools
from scipy import stats
t=ad.read_h5ad('/app/analysis/results/GSE255460_allcells_target_counts.h5ad'); cid=t.var_names[t.var.symbol.astype(str).eq('CTSS')][0]
o=t.obs.copy(); o['CTSS_count']=t[:,cid].X.toarray().ravel().astype(float); o['detected']=o.CTSS_count>0
def pb(groups):
 g=o.groupby(groups,observed=True).agg(CTSS_count=('CTSS_count','sum'),library_total=('total_counts','sum'),n_cells=('CTSS_count','size'),detected=('detected','sum')).reset_index(); g['CPM']=1e6*g.CTSS_count/g.library_total; g['log2CPM1']=np.log2(g.CPM+1); g['detect_fraction']=g.detected/g.n_cells; return g
def exact(vals,lab):
 vals=np.asarray(vals,float); lab=np.asarray(lab); a=vals[lab=='OA']; b=vals[lab=='Control']; obs=a.mean()-b.mean(); pool=np.r_[a,b]; ds=[]
 for idx in itertools.combinations(range(len(pool)),len(a)):
  m=np.zeros(len(pool),bool); m[list(idx)]=True; ds.append(pool[m].mean()-pool[~m].mean())
 return obs,(np.abs(ds)>=abs(obs)-1e-12).mean()
g=pb(['donor','condition']); print(g.to_string(index=False)); obs,p=exact(g.log2CPM1,g.condition); print('OA-control difference',obs,'exact p',p,'MWU',stats.mannwhitneyu(g[g.condition=='OA'].log2CPM1,g[g.condition=='Control'].log2CPM1).pvalue)
g.to_csv('/app/analysis/results/GSE255460_all148176_donor_CTSS.tsv',sep='\t',index=False)
w=pb(['donor','site']); w=w[w.site.isin(['NWB','WB'])]; piv=w.pivot(index='donor',columns='site',values='log2CPM1').dropna(); d=piv.WB-piv.NWB
bits=np.array(list(itertools.product([1,-1],repeat=len(d)))); means=(bits*d.to_numpy()).mean(1); p2=(np.abs(means)>=abs(d.mean())-1e-12).mean()
print('\nWB-NWB'); print(w.to_string(index=False)); print('difference',d.mean(),'paired t',stats.ttest_rel(piv.WB,piv.NWB).pvalue,'wilcoxon',stats.wilcoxon(d).pvalue,'signflip',p2)
w.to_csv('/app/analysis/results/GSE255460_all148176_WB_NWB_CTSS.tsv',sep='\t',index=False)
