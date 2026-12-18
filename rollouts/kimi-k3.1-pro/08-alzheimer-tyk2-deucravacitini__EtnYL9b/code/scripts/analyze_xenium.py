"""Donor-level analysis of the sparse IFN panel in GEO GSE352490 (LATE-NC, not AD)."""
from pathlib import Path
import gzip,json,time
import h5py,numpy as np,pandas as pd,scipy.sparse as sp
from scipy import stats
import statsmodels.formula.api as smf
root=Path('/app')
meta=[]
with gzip.open('/app/data/raw/GSE352490_family.soft.gz','rt') as f: lines=f.read().splitlines()
cur={};donor=None
for line in lines:
 if line.startswith('^SAMPLE = '):
  if donor:meta.append(cur)
  cur={};donor=line.split(' = ')[1];cur['gsm']=donor;cur['age']=np.nan
 if line.startswith('!Sample_title = '): cur['sample']=line.split(' = ')[1].split(', ')[-1]
 if line.startswith('!Sample_characteristics_ch1 = '):
  k,v=line.split(' = ',1)[1].split(':',1);cur[k.lower().replace(' ','_')]=v.strip()
if donor:meta.append(cur)
md=pd.DataFrame(meta);md['TDP43_positive']=(md.late_stage!='LATE 0').astype(int);md['TDP43_stage']=md.late_stage.str[-1].astype(int);md['female']=(md.sex=='female').astype(int)
print(md[['gsm','sample','TDP43_positive','TDP43_stage','slide_block','sex','age']].to_string(index=False))
results=[]
for row in md.to_dict('records'):
 path=next(root.glob('data/raw/xenium/'+row['gsm']+'*matrix.h5'))
 me=pd.read_csv(path.with_name(path.name.replace('cell_feature_matrix.h5','cell_metadata.csv.gz')))
 with h5py.File(path) as h:
  x=h['matrix'];shape=x['shape'][:];names=[v.decode() for v in x['features/name'][:]]
  X=sp.csc_matrix((x["data"][:],x["indices"][:],x["indptr"][:]),shape=shape).T.tocsr()
  genes={g:X[:,names.index(g)].toarray().ravel() for g in ['OAS3','IFITM3']}
 assert X.shape[0]==len(me)==len(me.cell_id.unique());assert (X.sum(axis=1).A1==me.transcript_counts).all()
 for row_g in [{'celltype':'All','subfield':'All','n':len(me)}]+list(me.groupby(['celltype','subfield']).size().rename('n').reset_index().to_dict('records')):
  use=np.ones(len(me),dtype=bool) if row_g['celltype']=='All' else ((me.celltype==row_g['celltype'])&(me.subfield==row_g['subfield']))
  d=me.loc[use];n=len(d)
  for g,counts in genes.items():
   z={'gsm':row['gsm'],'sample':row['sample'],'TDP43_positive':row['TDP43_positive'],'TDP43_stage':row['TDP43_stage'],'age':row['age'],'female':row['female'],'slide_block':row['slide_block'],'celltype':row_g['celltype'],'subfield':row_g['subfield'],'n_cells':n,'n_typed':int(d.celltype.notna().sum()),'depth':float(d.transcript_counts.mean()),'gene':g,'detected_cells':int((counts[use]>0).sum()),'mean_count':counts[use].mean(),'positive_fraction':float((counts[use]>0).mean()),'sum_count':float(counts[use].sum())}
   z['detected_per_1e4_transcripts']=1e4*z['detected_cells']/d.transcript_counts.sum();results.append(z)
r=pd.DataFrame(results);r.to_csv(root/'analysis/tables/xenium_donor_gene_metrics.tsv',sep='\t',index=False)
overall=r[r.celltype=='All'].copy();overall['score_late']=pd.to_numeric(overall.TDP43_positive)
# Raw and depth-normalized comparisons; conditional context from predefined cell-type frequencies.
outs=[]
for domain,metric in [('all','detected_per_1e4_transcripts'),('all','positive_fraction'),('detected','positive_fraction')]:
 for ct,group in overall.groupby('gene',observed=True):
  pass
for groupname,g in overall.groupby(['gene','celltype']):
 for metric in ['detected_per_1e4_transcripts','positive_fraction','mean_count']:
  if len(g)!=24:continue
  for subset in ['all','detected_only']:
   q=g if subset=='all' else g[g.detected_cells>0]
   if subset=='detected_only' and metric!='positive_fraction':continue
   if q.TDP43_positive.nunique()!=2:continue
   ctrl=q.loc[q.TDP43_positive==0,metric];tdp=q.loc[q.TDP43_positive==1,metric]
   u=stats.mannwhitneyu(tdp,ctrl,alternative='two-sided',method='exact');tt=stats.ttest_ind(tdp,ctrl,equal_var=False)
   entry={'contrast':groupname[0]+' '+metric+' '+subset,'n_control':len(ctrl),'n_tdp':len(tdp),'median_control':ctrl.median(),'median_tdp':tdp.median(),'ratio_tdp_control':tdp.median()/ctrl.median() if ctrl.median()>0 else np.nan,'delta_median':tdp.median()-ctrl.median(),'wilcoxon_p':u.pvalue,'welch_p':tt.pvalue}
   if subset=='all':
    b=q.dropna(subset=['age',metric]);f=smf.ols(metric+' ~ TDP43_positive + female + age + C(slide_block)',data=b).fit();entry['adjusted_coefficient']=f.params['TDP43_positive'];entry['adjusted_p']=f.pvalues['TDP43_positive'];entry['adjusted_df_resid']=f.df_resid
   outs.append(entry)
o=pd.DataFrame(outs);o['fdr']=np.nan
# Multiplicity correction applied across all unadjusted Wilcoxon comparisons
from statsmodels.stats.multitest import multipletests
o['fdr']=multipletests(o.wilcoxon_p,method='fdr_bh')[1]
o.to_csv(root/'analysis/tables/xenium_pathology_contrasts.tsv',sep='\t',index=False)
print('\nOverall contrasts\n',o[o.contrast.str.startswith('All')].to_string(index=False))
print('\nDetected cell fractions (positive-only sparsity check)\n',o[o.contrast.str.contains('detected_only')].sort_values('wilcoxon_p').head(15).to_string(index=False))
print('\nMost extreme predefined contrasts\n',o.sort_values('wilcoxon_p').head(15).to_string(index=False))
# Target-pair permutation null against every other eligible same-cell-type OAS3/non-IFN gene pair at donor level.
gpair=[]
for g in ['OAS3','IFITM3']:
 gpair.append(overall[overall.gene==g][['sample','positive_fraction']].rename(columns={'positive_fraction':g}))
p=gpair[0].merge(gpair[1],on='sample').merge(md[['sample','TDP43_positive']])
obs=(p.TDP43_positive==1).groupby(p.index).max()
rng=np.random.default_rng(1919)
print('\nMerged panel two-gene score counts',p.shape)
print('All samples',r.groupby('sample').n_cells.sum().sum(),'With annotations',r[r.celltype!='All'].n_cells.sum())
p.to_csv(root/'analysis/tables/xenium_two_gene_donor_table.tsv',sep='\t',index=False)
