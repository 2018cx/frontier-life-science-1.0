# Cross-platform: crizotinib L1000 signatures (GSE70138, all compounds as reference) vs GLS knockdown differential expression (GSE75793).
# Similarity = Pearson correlation between a compound's L1000 z-score vector and the siGLS t-statistic vector over shared genes
# (positive = phenocopies GLS knockdown; negative = opposes it). Crizotinib is ranked against every other compound in the same cell line/dose/time.
import h5py, numpy as np, pandas as pd
f=h5py.File('/app/data/raw/lincs/lincs_l5.gctx','r'); M=f['0/DATA/0/matrix']
col=[x.decode() for x in f['0/META/COL/id'][:]]; row=[x.decode() for x in f['0/META/ROW/id'][:]]
sig=pd.read_csv('/app/data/raw/lincs/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz',sep='\t').set_index('sig_id').loc[col]
sym=np.load('/app/data/raw/lincs_symbols.npy',allow_pickle=True).astype(str)
de=pd.read_csv('/app/analysis/tables/GSE75793_siGLS_de.csv').set_index('gene')
sym2idx=pd.Series(np.arange(len(sym)),index=sym); common=[g for g in de.index if g in sym2idx.index]
ci=sym2idx[common].values; t=de.loc[common,'t'].values.astype(float); t=(t-t.mean())/t.std()
print('shared genes',len(common))
sel=(sig.pert_type.values=='trt_cp')&(sig.pert_idose.values=='10.0 um')&(sig.pert_itime.values=='24 h')
idx=np.where(sel)[0]; sims=np.empty(len(idx))
for st in range(0,len(idx),3000):
    ii=idx[st:st+3000]; B=M[ii,:][:,ci].astype(np.float64); B=(B-B.mean(1,keepdims=True))/(B.std(1,keepdims=True)+1e-9); sims[st:st+len(ii)]=B@t/len(t)
S=sig.iloc[idx][['pert_iname','cell_id','pert_idose','pert_itime']].copy(); S['sim']=sims
S.to_csv('/app/analysis/tables/lincs_allcpds_vs_GLSKD_sim.csv.gz',index=False)
cr=S[S.pert_iname=='crizotinib']
rows=[]
for c,g in S.groupby('cell_id'):
    x=g.sim.values; v=g.loc[g.pert_iname=='crizotinib','sim'].values
    if len(v)==0: continue
    rows.append(dict(cell=c,n_cpds=len(x),criz_sim=v.mean(),criz_pct_same_dir=100*(x<v.mean()).mean(),criz_pct_rank_from_top_inverse=100*(x>v.mean()).mean(),pct_cpds_more_similar_than_top5pct=None))
R=pd.DataFrame(rows); print(R.round(3).to_string()); R.to_csv('/app/analysis/tables/criz_vs_GLSKD_percentile_by_cell.csv',index=False)
print('\nTop 10 compounds most similar (phenocopy) to GLS knockdown, averaged across the 9 core cell lines:')
core=['A375','A549','HA1E','HCC515','HEPG2','MCF7','PC3','HT29','YAPC','HELA','HS578T','MDAMB231','SKBR3','MCF10A','BT20']
G=S.groupby('pert_iname').sim.agg(['mean','count']).sort_values('mean')
print(G.tail(10).round(3).to_string()); print('\nMost inverse:'); print(G.head(10).round(3).to_string())
print('\ncrizotinib rank (phenocopy direction) among',len(G),'compounds:',int((G['mean']>G.loc['crizotinib','mean']).sum())+1,'| rank from inverse end:',int((G['mean']<G.loc['crizotinib','mean']).sum())+1)
print('kinase inhibitors for context:'); print(G.loc[[k for k in ['crizotinib','PHA-665752','TAE-684','ceritinib','capmatinib','sunitinib','BMS-777607','foretinib','cabozantinib','NVP-TAE-684','SGX-523','AMG-458'] if k in G.index]].round(3).to_string())
