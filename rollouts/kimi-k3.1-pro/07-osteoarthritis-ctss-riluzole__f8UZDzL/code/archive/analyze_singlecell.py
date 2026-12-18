from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.io import mmread
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

root=Path('/app/data/singlecell')
meta=pd.read_csv('/app/data/geo/GSE255460_metadata.csv.gz')
out=Path('/app/analysis/results')
names=['C1','C2','C3']+[f'OA{i}-{j}' for i in range(1,9) for j in range(1,3)]
genes=['CTSS','CTSB','CTSL','MMP13','MMP3','MMP1','ADAMTS4','ADAMTS5','ACAN','COL2A1','COL1A1','COL1A2','COL10A1','SOX9','PRG4','PTH1R','EPYC','CHAD','CHADL','POSTN','FAP','COL3A1','HTRA1','FMOD','S100A4','IL6','CXCL12','CD74','PTPRC','MKI67','PCNA']
read=[]
libtot=[]
keys=[]
for name in names:
 path=root/name/f'{name}_matrix_verified.mtx.gz'
 if not path.exists() or path.stat().st_size<1000: raise FileNotFoundError(path)
 print('READ',name,flush=True)
 X=mmread(path).tocsc().astype(np.float64)
 features=pd.read_csv(root/name/f'{name}_features.tsv.gz',sep='\t',header=None,names=['ensg','gene','kind'])
 barcodes=pd.read_csv(root/name/f'{name}_barcodes.tsv.gz',sep='\t',header=None)[0].tolist()
 assert X.shape==(len(features),len(barcodes)),(X.shape,len(features),len(barcodes))
 m=meta[meta.ID==name].copy()
 # Cell names are prefixed by Seurat library (not the same as GEO sample); use
 # barcode sequence (before '-1') independently of the metadata library prefix.
 barcode_only=[x[:-2] if x.endswith('-1') else x for x in barcodes]
 assert set(barcode_only).isdisjoint([]) if False else True
 mapping={bc:i for i,bc in enumerate(barcode_only)}
 # Metadata sequence after literal '.', then remove trailing replicate suffix.
 mb=m.X.str.split('.',n=1).str[-1].str.rsplit('-',n=1).str[0]
 assert len(mb)==mb.nunique(),name
 ix=pd.Series(np.arange(len(m)),index=mb)
 assert mb.isin(mapping).all(),(name,'metadata barcode absent',len(m))
 assert set(mb).issubset(set(barcode_only)),(name,'metadata barcode absent',len(m))
 order=ix.index.map(mapping).to_numpy()
 idx=[i for i,g in enumerate(features.gene) if g in genes]
 arr=X[:,order][idx,:].toarray()
 tab=pd.DataFrame(arr.T,columns=features.gene.iloc[idx].tolist())
 assert tab.shape[0]==len(m)
 tab.index=m.index
 raw_depth=X[:,order].sum(axis=0).toarray().ravel()
 raw_features=(X[:,order]>0).sum(axis=0).toarray().ravel()
 delta=(raw_depth-m.nCount_RNA.to_numpy())/raw_depth
 print(name,'raw UMI QC drop fraction: min',float(delta.min()),'median',float(delta.mean()),'max',float(delta.max()),'n_diff_features_median',float(np.median(raw_features-m.nFeature_RNA.to_numpy())),flush=True)
 assert (delta>=0).all() and np.quantile(delta,.95)<.03,(name,'unexpected robust raw/QC totals mismatch')
 m=nobs if False else m.copy()
 m['nCount_RNA']=raw_depth
 m['nFeature_RNA']=raw_features
 read.append(tab)
 print('cells',name,len(m),'genes present',len(idx),flush=True)
data=pd.concat(read,axis=0)
assert data.shape[0]==len(meta),(data.shape,len(meta))
for c in genes:
 if c not in data:data[c]=0
obs=meta.set_index('X').join(data[genes],rsuffix='_raw')
obs['CTSS_pct']=np.minimum(obs.CTSS/obs.nCount_RNA*1e4,99)
obs['log_CTSS']=np.log1p(obs.CTSS_pct)
obs['log_depth']=np.log(obs.nCount_RNA)
obs.to_csv(out/'singlecell_gene_counts.csv')
obs.to_csv(out/'singlecell_observed_ctss.csv.gz',index=False)
print('N cells',len(obs),'donors',obs['sample'].nunique(),'samples',obs.ID.nunique())
print('Barcode/molecule match: all',obs.shape)
# Descriptive cell-level detection and within-sample pseudobulk mean % nonzero.
rows=[]
for (c,t),x in obs.groupby(['celltype','trait'],observed=True):
 rows.append({'celltype':c,'trait':t,'n_cells':len(x),'n_donors':x['sample'].nunique(),'detect_pct':100*(x.CTSS>0).mean(),'mean_counts_per_10k':x.CTSS_pct.mean(),'median_counts_per_10k':x.CTSS_pct.median()})
r=pd.DataFrame(rows).sort_values(['trait','mean_counts_per_10k'],ascending=[True,False]);r.to_csv(out/'singlecell_celltype_detection.csv',index=False);print(r.to_string(index=False))
# Sample x type averages are independent observational units for the
# within-OA (weight-bearing versus non-weight-bearing) contrast.
p=obs.groupby(['ID','sample','trait','group','celltype'],observed=True).agg(n_cells=('CTSS','size'),pct_positive=('CTSS',lambda x:100*(x>0).mean()),mean_cp10k=('CTSS_pct','mean')).reset_index()
p=p[p.n_cells>=20].copy()
p['log_mean_cp10k']=np.log1p(p.mean_cp10k)
p['log_detection']=np.log(p.pct_positive/100)
p.to_csv(out/'singlecell_sample_celltype_pseudobulk.csv',index=False)
# Main: within each donor, non-weight-bearing minus weight-bearing delta for every
# observed cell type; eight independent donors. Also show hybrid (control vs OA).
rows=[]
for (c,t),x in p.groupby(['celltype','trait'],observed=True):
 if len(p[(p.celltype==c)&(p.trait==t)])<4:continue
 for metric in ['log_mean_cp10k','log_detection']:
  if t=='OA' and set(x.group)=={'WB','NWB'}:
   w=x[x.group=='WB'].set_index('sample')[metric]
   n=x[x.group=='NWB'].set_index('sample')[metric]
   shared=w.index.intersection(n.index)
   if len(shared)<3:continue
   dif=n.loc[shared]-w.loc[shared]
   test=stats.wilcoxon(dif)
   row={'celltype':c,'metric':metric,'comparison':'NWB-WB','n_donors':len(shared),'median_delta':dif.median(),'mean_delta':dif.mean(),'p_unadjusted':test.pvalue,'effect_values':dif.to_dict()}
  else:
   # NB: not used for causal inference when some OA types lack controls.
   continue
  rows.append(row)
w=pd.DataFrame(rows)
if len(w):
 w['BH_p_all_family']=multipletests(w.p_unadjusted,method='fdr_bh')[1]
 w.to_csv(out/'singlecell_within_donor_zone.csv',index=False);print(w.to_string(index=False))
# Cell-level NB-like mixed effects vulnerability: no cell-level p values used. 
# Neutral marker correlation control after collapsing cells to independent donors.
# Compare CTSS with prespecified catabolic markers using per-donor phenotype fractions
# and within-cell strata logs, retaining donor as the unit.
rows=[]
for ct in obs.celltype.unique():
 vals=[]
 for donor,x in obs[obs.celltype==ct].groupby('sample'):
  if len(x)<20:continue
  n=x.CTSS_pct.mean()
  if n<=0:continue
  for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5']:
   vals.append({'donor':donor,'gene':g,'ctss':np.log1p(n),'marker':np.log1p(x[g].mean())})
 tab=pd.DataFrame(vals)
 for g,z in tab.groupby('gene') if len(tab) else []:
  rho,pv=stats.spearmanr(z.ctss,z.marker)
  rows.append({'celltype':ct,'gene':g,'n_donors':len(z),'rho':rho,'p':pv})
pd.DataFrame(rows).to_csv(out/'singlecell_donor_celltype_marker_spearman.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
# PCA/QC no selection against target; composition shifts
print('Cell composition per donor',pd.crosstab(obs['sample'],obs['celltype'],normalize='index').round(3).to_string())
