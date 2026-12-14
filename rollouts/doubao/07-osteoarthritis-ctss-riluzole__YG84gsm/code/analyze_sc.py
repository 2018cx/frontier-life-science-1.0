import os, json, warnings
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc
import scipy.io as sio
from scipy.stats import spearmanr, mannwhitneyu, ttest_ind
warnings.filterwarnings('ignore')
sc.settings.verbosity = 1
DATA='/app/analysis/link1_data'; OUT='/app/analysis/output'; os.makedirs(OUT, exist_ok=True)
SAMPLES={'C2':('control','C2'),'C3':('control','C3'),'OA2_NWB':('OA','OA2'),'OA4_NWB':('OA','OA4'),'OA8_NWB':('OA','OA8')}
ensg2sym=dict(l.rstrip('\n').split('\t') for l in open(f'{DATA}/ensg_symbol.tsv'))
sym2ensg={v:k for k,v in ensg2sym.items()}

def knee_threshold(totals):
    s=np.sort(totals)[::-1].astype(float); s=s[s>0]; n=len(s)
    x=np.log10(np.arange(1,n+1)); y=np.log10(s)
    xn=(x-x.min())/(x.max()-x.min()); yn=(y-y.min())/(y.max()-y.min())
    i=int(np.argmax(xn+yn))
    return float(s[i]), i+1

def load(label, condition, donor):
    b=f'{DATA}/{label}/bus'
    M=sio.mmread(f'{b}/genecounts.mtx').tocsr()
    genes=[g.strip() for g in open(f'{b}/genecounts.genes.txt')]
    bc=[x.strip() for x in open(f'{b}/genecounts.barcodes.txt')]
    ad=sc.AnnData(X=M); ad.var_names=genes
    ad.var['symbol']=[ensg2sym.get(g,g.split('.')[0]) for g in genes]
    ad.obs_names=[f'{label}:{x}' for x in bc]
    ad.obs['sample']=label; ad.obs['condition']=condition; ad.obs['donor']=donor
    sc.pp.calculate_qc_metrics(ad, percent_top=None, log1p=False, inplace=True)
    mito=[g for g,s in zip(ad.var_names, ad.var['symbol']) if s.startswith('MT-')]
    ad.obs['pct_mito']=np.ravel(ad[:,mito].X.sum(axis=1))/np.maximum(ad.obs['total_counts'].values,1)*100
    knee, rank = knee_threshold(ad.obs['total_counts'].values)
    keep=(ad.obs['total_counts']>=max(knee,300)) & (ad.obs['n_genes_by_counts']>=200) & (ad.obs['pct_mito']<20)
    out={'sample':label,'raw_barcodes':int(ad.n_obs),'knee_umi':round(knee,1),'knee_rank':rank,'cells_kept':int(keep.sum()),
         'median_umi_kept':float(np.median(ad.obs.loc[keep,'total_counts'])),'median_genes_kept':float(np.median(ad.obs.loc[keep,'n_genes_by_counts'])),
         'median_pct_mito_kept':float(np.median(ad.obs.loc[keep,'pct_mito']))}
    print(json.dumps(out))
    return ad[keep].copy(), out

qc=[]; ads=[]
for k,(c,d) in SAMPLES.items():
    if os.path.exists(f'{DATA}/{k}/bus/genecounts.mtx'):
        ad,o=load(k,c,d); ads.append(ad); qc.append(o)
pd.DataFrame(qc).to_csv(f'{OUT}/qc_summary.csv', index=False)
adata=sc.concat(ads, join='outer', fill_value=0, index_unique=None)
adata.var['symbol']=[ensg2sym.get(g,g.split('.')[0]) for g in adata.var_names]
print('total cells:', adata.n_obs, 'genes:', adata.n_vars)
counts=adata.copy()

# normalize + integrate + cluster
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata); adata.raw=adata
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor='seurat', batch_key='sample')
adata=adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=40, svd_solver='arpack')
sc.external.pp.harmony_integrate(adata, key='sample'); rep='X_pca_harmony'
sc.pp.neighbors(adata, n_neighbors=15, use_rep=rep)
sc.tl.umap(adata, min_dist=0.4)
sc.tl.leiden(adata, resolution=0.8, key_added='leiden_0.8')
sc.tl.leiden(adata, resolution=0.4, key_added='leiden_0.4')

# marker scores on log-normalized data (raw slot)
raw=adata.raw.to_adata()
modules={
 'catabolic':['MMP13','MMP1','MMP3','MMP2','ADAMTS4','ADAMTS5','COL10A1','SPP1','IBSP','RUNX2','IL6','CCL2','PTGS2','INHBA'],
 'homeostatic':['COL2A1','ACAN','SOX9','COMP','CHAD','MATN3','PRG4'],
 'fibrotic':['COL1A1','COL1A2','COL3A1','DCN','LUM','TAGLN','MYL9','ACTG2'],
 'immune':['PTPRC','LST1','C1QA','CD68','TYROBP'],
 'endothelial':['PECAM1','VWF','CLDN5'],
}
for name, genes in modules.items():
    have=[g for g in genes if g in set(raw.var['symbol'])]
    sc.tl.score_genes(raw, gene_list=[sym2ensg[g] for g in have], score_name=f'{name}_score')
    adata.obs[f'{name}_score']=raw.obs[f'{name}_score']
# ensure CTSS expression in obs
ctss=sym2ensg['CTSS']
adata.obs['CTSS_log1p']=np.ravel(raw[:,ctss].X)
adata.obs['CTSS_raw']=np.ravel(counts[:,ctss].X)
adata.obs['CTSS_on']=adata.obs['CTSS_raw']>0

# cluster marker DE (Wilcoxon) at resolution 0.8
raw.obs['leiden_0.8']=adata.obs['leiden_0.8'].astype(str).values
sc.tl.rank_genes_groups(raw, groupby='leiden_0.8', method='wilcoxon', n_genes=30, pts=True)
deg=sc.get.rank_genes_groups_df(raw, group=None)
deg['symbol']=deg['names'].map(ensg2sym)
deg.to_csv(f'{OUT}/cluster_markers_leiden08.csv', index=False)

# per-cluster CTSS and module table
clusters=sorted(adata.obs['leiden_0.8'].unique(), key=lambda x:int(x))
rows=[]
for cl in clusters:
    m=adata.obs['leiden_0.8']==cl
    sub=adata.obs[m]
    rows.append({'cluster':cl,'n_cells':int(m.sum()),
        'pct_CTSS':round(100*sub['CTSS_on'].mean(),2),
        'mean_CTSS_log1p':round(sub['CTSS_log1p'].mean(),4),
        'mean_catabolic':round(sub['catabolic_score'].mean(),3),
        'mean_homeostatic':round(sub['homeostatic_score'].mean(),3),
        'mean_fibrotic':round(sub['fibrotic_score'].mean(),3),
        'mean_immune':round(sub['immune_score'].mean(),3),
        'pct_OA':round(100*(sub['condition']=='OA').mean(),1)})
pd.DataFrame(rows).to_csv(f'{OUT}/cluster_summary.csv', index=False)

# CTSS DE per cluster vs rest (Wilcoxon on log1p CTSS) and vs homeostatic cells
de_rows=[]
for cl in clusters:
    a=adata.obs.loc[adata.obs['leiden_0.8']==cl,'CTSS_log1p']; b=adata.obs.loc[adata.obs['leiden_0.8']!=cl,'CTSS_log1p']
    u,p=mannwhitneyu(a,b, alternative='greater')
    de_rows.append({'cluster':cl,'mean_CTSS':a.mean(),'rest_mean':b.mean(),'MWU_p_greater':p,'log2FC_approx':a.mean()-b.mean()})
pd.DataFrame(de_rows).to_csv(f'{OUT}/ctss_cluster_de.csv', index=False)

# cell-level Spearman CTSS vs scores
corr_rows=[]
for name in modules:
    r,p=spearmanr(adata.obs['CTSS_log1p'], adata.obs[f'{name}_score'])
    corr_rows.append({'score':name,'spearman_r':r,'p':p})
# key individual genes
for g in ['MMP13','MMP1','MMP3','ADAMTS5','COL10A1','SPP1','COL2A1','ACAN','COL1A1','LUM','C1QA']:
    if g in sym2ensg:
        v=np.ravel(raw[:,sym2ensg[g]].X)
        r,p=spearmanr(adata.obs['CTSS_log1p'], v)
        corr_rows.append({'score':'gene:'+g,'spearman_r':r,'p':p})
pd.DataFrame(corr_rows).to_csv(f'{OUT}/ctss_correlations.csv', index=False)

# donor-level pseudobulk
ctss_counts=np.ravel(counts[:,ctss].X)
lib_sizes=np.ravel(counts.X.sum(axis=1))
pb=[]
for donor, idx in adata.obs.groupby('donor').groups.items():
    sub=adata.obs.loc[idx]
    cc=ctss_counts[adata.obs.index.get_indexer(idx)]
    ls=lib_sizes[adata.obs.index.get_indexer(idx)]
    pb.append({'donor':donor,'condition':sub['condition'].iloc[0],'n_cells':len(sub),
      'CTSS_pct':100*sub['CTSS_on'].mean(),'CTSS_mean_log1p':sub['CTSS_log1p'].mean(),
      'CTSS_counts':int(cc.sum()),'lib_size':int(ls.sum()),
      'CTSS_log2cpm':np.log2((cc.sum()+0.5)/(ls.sum())*1e6),
      'catabolic_score':sub['catabolic_score'].mean(),'fibrotic_score':sub['fibrotic_score'].mean(),
      'homeostatic_score':sub['homeostatic_score'].mean()})
pb=pd.DataFrame(pb); pb.to_csv(f'{OUT}/donor_pseudobulk.csv', index=False)
oa=pb[pb.condition=='OA']; ct=pb[pb.condition=='control']
tests={}
for col in ['CTSS_mean_log1p','CTSS_pct','CTSS_log2cpm','catabolic_score','fibrotic_score','homeostatic_score']:
    t,pt=ttest_ind(oa[col],ct[col],equal_var=False)
    try: u,pu=mannwhitneyu(oa[col],ct[col])
    except Exception: u,pu=np.nan,np.nan
    tests[col]={'OA_mean':float(oa[col].mean()),'control_mean':float(ct[col].mean()),
                'welch_t':float(t),'welch_p':float(pt),'MWU_p':float(pu),'log2diff':float(oa[col].mean()-ct[col].mean())}
# donor-level correlation CTSS vs catabolic
r,p=spearmanr(pb['CTSS_mean_log1p'], pb['catabolic_score'])
tests['donor_CTSS_vs_catabolic_spearman']={'r':float(r),'p':float(p)}
r2,p2=spearmanr(pb['CTSS_log2cpm'], pb['catabolic_score'])
tests['donor_CTSSlog2cpm_vs_catabolic_spearman']={'r':float(r2),'p':float(p2)}
json.dump(tests, open(f'{OUT}/condition_tests.json','w'), indent=2)
adata.write_h5ad(f'{OUT}/integrated.h5ad')
print('DONE cells', adata.n_obs)
