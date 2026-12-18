'''Null-calibrated, donor-level Xenium analysis. All genes included on panel are empirical comparators.'''
from pathlib import Path
import h5py,numpy as np,pandas as pd,scipy.sparse as sp,statsmodels.formula.api as smf
from scipy import stats
root=Path('/app')
rows=[];donors=[]
files=sorted(root.glob('data/raw/xenium/*matrix.h5'))
for f in files:
 sample=f.name.removesuffix('_cell_feature_matrix.h5').split('_',1)[1].replace('_','-')
 md=pd.read_csv(f.with_name(f.name.replace('cell_feature_matrix.h5','cell_metadata.csv.gz')))
 use=md.celltype.notna()&md.celltype_depth_ok_nCount_ge6&md.qc_pass.astype(bool)
 md=md.loc[use].copy()
 with h5py.File(f) as h:
  x=h['matrix'];names=np.array([i.decode() for i in x['features/name'][:]])
  X=sp.csc_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=x['shape'][:]).T.tocsr()[use.values]
 total=(X.sum(axis=1).A1);det=(X>0).sum(axis=0).A1;mean=total/X.shape[0]
 donors.append({'sample':sample,'depth':np.median(total),'n_typed_qc':X.shape[0], 'n_cells':len(md),**{f'N_{g}':n for g,n in md.celltype.value_counts().to_dict().items()},**{f'frac_{g}':n/len(md) for g,n in md.celltype.value_counts().to_dict().items()}})
 # CPM is especially influenced by detection depth; report null calibration for all three scores.
 for j,g in enumerate(names):
  if g.endswith('_cryptic'):continue
  rows.append({'sample':sample,'gene':g,'detected_cells':det[j],'n_cells':X.shape[0],'positive_fraction':det[j]/X.shape[0],'depth':total.sum(),'cp10k':total[j]/(total.sum()/1e4),'counts_per_1e4_cells':det[j]/X.shape[0]*1e4,'detected_per_1e4_transcripts':det[j]/(total.sum()/1e4),'mean_count':total[j]/X.shape[0]})
 print(sample,flush=True)
g=pd.DataFrame(rows);d=pd.DataFrame(donors)
# Parse raw sample-metadata stored from main analysis
r=pd.read_csv(root/'analysis/tables/xenium_donor_gene_metrics.tsv',sep='\t');md=r[r.celltype=='All'][['sample','TDP43_positive','TDP43_stage','age','female','slide_block']].drop_duplicates()
d=md.merge(d,on='sample');g=g.merge(md,on='sample')
# Avoid indexed computational duplication: donor-specific counts of the two genes both raw and normalized.
for c in ['n_typed_qc','depth','n_cells']+list(d.columns[d.columns.str.startswith('frac_')]):
 print(c,d.groupby('TDP43_positive')[c].median().to_dict())
# Entire panel controls OAS3/IFITM3 against genes detected >=15 cells/donor, not just preselected nulls
res=[]
for gene,x in g.groupby('gene'):
 for metric in ['positive_fraction','mean_count','detected_per_1e4_transcripts','cp10k']:
  if (x.detected_cells<15).sum()>0:continue
  x=x.copy()
  c=x.loc[x.TDP43_positive==0,metric];p=x.loc[x.TDP43_positive==1,metric]
  res.append({'gene':gene,'metric':metric,'median_control':c.median(),'median_tdp':p.median(),'delta':p.median()-c.median(),'ratio':p.median()/c.median() if c.median()!=0 else np.nan,'p':stats.mannwhitneyu(p,c,method='exact').pvalue,'n_all':len(x)})
res=pd.DataFrame(res)
for metric in res.metric.unique():
 target=res[(res.metric==metric)&res.gene.isin(['OAS3','IFITM3'])]
 pool=res[res.metric==metric]
 print('\nMETRIC',metric,'TARGETS\n',target.to_string(index=False))
 for i,x in target.iterrows():
  print(x.gene,'percentile abs median delta',stats.percentileofscore(abs(pool.delta),abs(x.delta)),'empirical P',((pool.delta.abs()>=abs(x.delta)).sum()+1)/(len(pool)+1),'one-sided higher empirical P',((pool.delta>=x.delta).sum()+1)/(len(pool)+1))
res.to_csv(root/'analysis/tables/xenium_all_gene_null.tsv',sep='\t',index=False)
d.to_csv(root/'analysis/tables/xenium_donor_covariates.tsv',sep='\t',index=False)
print('\nDONOR invariant vs pathology')
for col in ['cp10k','positive_fraction','mean_count']:
 import statsmodels.formula.api as smf
 z=g[np.isin(g.gene,['OAS3','IFITM3'])].copy()
 if col!='positive_fraction':pass
print('Genes null total',res.metric.value_counts())
print('Specific target panel range',g[g.gene.isin(['OAS3','IFITM3'])].pivot(index='sample',columns='gene',values='positive_fraction').to_string())
from statsmodels.stats.multitest import multipletests
assert d.shape[0]==24 and d.TDP43_positive.notna().all()
res["fdr_within_metric"]=np.nan
for metric in res.metric.unique():
 res.loc[res.metric==metric,"fdr_within_metric"]=multipletests(res.loc[res.metric==metric,"p"],method="fdr_bh")[1]
 for gene in ["OAS3","IFITM3"]:
  idx=(res.metric==metric)&(res.gene==gene)
  if not idx.any():continue
  pool=res.loc[res.metric==metric]
  x=pool.loc[pool.gene==gene].iloc[0]
  res.loc[idx,"empirical_p_abs"]=((pool.delta.abs()>=abs(x.delta)).sum()+1)/(len(pool)+1)
  res.loc[idx,"percentile_abs_delta"]=stats.percentileofscore(abs(pool.delta),abs(x.delta))
res.to_csv(root/"analysis/tables/xenium_all_gene_null.tsv",sep="\t",index=False)
print("TARGET SUMMARY\n",res[res.gene.isin(["OAS3","IFITM3"])].to_string(index=False))
print("DEPTH AND CELL COMPOSITION (Mann-Whitney exact)")
for col in ["n_typed_qc","depth"]+list(d.columns[d.columns.str.startswith("frac_")]):
 c=d.loc[d.TDP43_positive==0,col];p=d.loc[d.TDP43_positive==1,col]
 print(col,"control",c.median(),"tdp",p.median(),"p",stats.mannwhitneyu(p,c,method="exact").pvalue)
