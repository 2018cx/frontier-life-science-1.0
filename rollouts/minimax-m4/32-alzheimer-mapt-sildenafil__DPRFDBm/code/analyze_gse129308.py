import os,glob,re,json
import numpy as np,pandas as pd,h5py
from scipy import sparse,stats
from geo_extract import clean
from geo_meta import sample_table

D='/app/data/raw/GSE129308'
OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
meta=clean(sample_table('/app/data/raw/GSE129308_series_matrix.txt.gz'))
meta['file']=meta['gsm'].map(lambda x: glob.glob(f'{D}/{x}_*.h5')[0])
meta['donor']=meta['title'].str.extract(r'^(\d+)-')[0]
meta['sort']=meta['title'].str.extract(r'-(MAP2|AT8|NeuN|All_Nuclei)')[0]
meta['is_primary']=~meta['title'].str.startswith('6b-')
meta['group']=np.where(meta['disease'].str.contains('Alzheimer'),'AD',np.where(meta['disease'].str.contains('Healthy'),'Control','other'))
meta.to_csv(f'{OUT}/GSE129308_sample_metadata.tsv',sep='\t',index=False)

# Read each 10x h5, make gene x cell CSC and sum over cells.
rows=[]; gene_names=None; gene_ids=None
for _,m in meta.iterrows():
    p=m['file']
    with h5py.File(p,'r') as f:
        g=f['matrix']; shape=tuple(g['shape'][:]); data=g['data'][:]; indices=g['indices'][:]; indptr=g['indptr'][:]
        X=sparse.csc_matrix((data,indices,indptr),shape=shape)
        names=g['features']['name'][:].astype(str); ids=g['features']['id'][:].astype(str)
        if gene_names is None: gene_names=names; gene_ids=ids
        elif not np.array_equal(names,gene_names): raise RuntimeError('feature mismatch '+p)
        sums=np.asarray(X.sum(axis=1)).ravel().astype(np.int64)
        cell_tot=np.asarray(X.sum(axis=0)).ravel()
        rows.append({'gsm':m['gsm'],'title':m['title'],'donor':m['donor'],'sort':m['sort'],'group':m['group'],'is_primary':m['is_primary'],'n_cells':X.shape[1],'total_umi':int(sums.sum()),'median_cell_umi':float(np.median(cell_tot)),'mean_cell_umi':float(cell_tot.mean())})
        if 'counts' not in globals(): counts=[]
        counts.append(sums)
counts=np.vstack(counts).T # genes x samples
cnt=pd.DataFrame(counts,index=gene_names,columns=meta['gsm'])
cnt.index.name='gene'; cnt.to_csv(f'{OUT}/GSE129308_pseudobulk_counts.tsv.gz',sep='\t',compression='gzip')
pd.DataFrame(rows).to_csv(f'{OUT}/GSE129308_sample_qc.tsv',sep='\t',index=False)
# feature table
feat=pd.DataFrame({'gene':gene_names,'ensembl':gene_ids}); feat.to_csv(f'{OUT}/GSE129308_features.tsv',sep='\t',index=False)

# normalize pseudobulk CPM and log2(CPM+1)
lib=cnt.sum(axis=0)
cpm=cnt.div(lib,axis=1)*1e6
logcpm=np.log2(cpm+1)
logcpm.to_csv(f'{OUT}/GSE129308_log2cpm.tsv.gz',sep='\t',compression='gzip')

# genes of interest
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','VAMP2','SLC17A7','GAD1','GFAP','AIF1','C3','APOE','TREM2','HSPA1A','DDIT3','ATF3','JUN','FOS','CASP3','BAX','SOD2','NQO1','PDE5A','PRKG1','PRKG2','CREB1','ATF4']
present=[g for g in G if g in logcpm.index]
print('genes present',present)
sample=meta.set_index('gsm')
expr=logcpm.loc[present].T.join(sample[['donor','sort','group','is_primary']],how='left')
expr.to_csv(f'{OUT}/GSE129308_selected_expression.tsv',sep='\t')

# Primary paired AD comparison AT8 vs MAP2, donor-level.
def paired_table(gene):
    x=expr[expr['is_primary'] & (expr['group']=='AD') & expr['sort'].isin(['MAP2','AT8'])]
    piv=x.pivot(index='donor',columns='sort',values=gene).dropna()
    d=piv['AT8']-piv['MAP2']
    t,p=stats.ttest_rel(piv['AT8'],piv['MAP2'])
    try: w,pw=stats.wilcoxon(d)
    except Exception: pw=np.nan
    return {'gene':gene,'n_donors':len(d),'mean_AT8_minus_MAP2_log2cpm':d.mean(),'median_diff':d.median(),'paired_t':t,'paired_t_p':p,'wilcoxon_p':pw,'mean_AT8':piv['AT8'].mean(),'mean_MAP2':piv['MAP2'].mean()}
res=pd.DataFrame([paired_table(g) for g in present])
res.to_csv(f'{OUT}/GSE129308_AD_AT8_vs_MAP2.tsv',sep='\t',index=False)
print('\nAD paired AT8 vs MAP2')
print(res.to_string(index=False))

# AD MAP2 vs control MAP2 unpaired
def unpaired(gene):
    x=expr[expr['is_primary'] & expr['sort'].eq('MAP2')]
    a=x[x.group=='AD'][gene].dropna(); b=x[x.group=='Control'][gene].dropna()
    t,p=stats.ttest_ind(a,b,equal_var=False)
    u,pu=stats.mannwhitneyu(a,b,alternative='two-sided')
    return {'gene':gene,'n_AD':len(a),'n_Control':len(b),'mean_AD':a.mean(),'mean_Control':b.mean(),'diff_AD_minus_Control':a.mean()-b.mean(),'welch_p':p,'mannwhitney_p':pu}
res2=pd.DataFrame([unpaired(g) for g in present]); res2.to_csv(f'{OUT}/GSE129308_AD_MAP2_vs_Control.tsv',sep='\t',index=False)
print('\nAD MAP2 vs control MAP2')
print(res2.to_string(index=False))

# QC summary
qc=pd.DataFrame(rows)
print('\nQC')
print(qc.groupby(['group','sort']).agg(n=('gsm','size'),cells=('n_cells','sum'),median_umi=('median_cell_umi','median'),total_umi=('total_umi','sum')).to_string())
print('\nTop MAPT result')
print(res[res.gene=='MAPT'].to_string(index=False))
