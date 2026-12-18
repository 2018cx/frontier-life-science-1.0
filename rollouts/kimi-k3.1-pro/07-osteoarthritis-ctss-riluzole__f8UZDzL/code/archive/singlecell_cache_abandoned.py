"""Final donor-level inference from validated per-cell raw count table."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
OUT=Path('/app/analysis/results')
obs=pd.read_pickle(OUT/'GSE255460_selected_cells.pkl')
if 'zone' in obs:obs['group']=obs.zone
assert len(obs)==135896 and obs['sample'].nunique()==11
for gene in ['CTSS','MMP13','MMP3','MMP1','ADAMTS4','ADAMTS5','POSTN','FAP']:
 obs['norm_'+gene]=np.log1p(obs['cp10k_'+gene])-.03*np.log(obs.nCount_RNA)

def paired(v):
 v=np.asarray(v,float);v=v[v!=0]
 return {'n_donors':len(v),'positive_donors':int((v>0).sum()),'mean_delta':np.mean(v),
         'median_delta':np.median(v),'Wilcoxon_exact':stats.wilcoxon(v,method='exact').pvalue,
         'signflip_p':stats.permutation_test([v],lambda x:np.mean(x,axis=0),n_resamples=np.inf).pvalue}

def contrast(frame,celltype,gene):
 rows=[]
 for donor,z in frame.groupby('sample'):
  a=z[z.celltype==celltype];b=z[z.celltype!=celltype]
  if len(a)>=20 and len(b)>=20:
   x=a['cp10k_'+gene].mean();y=b['cp10k_'+gene].mean()
   rows.append([donor,np.log1p(x)-np.log1p(y),x,y,len(a)])
 return pd.DataFrame(rows,columns=['sample','delta','target_cp10k','background_cp10k','n_target'])

rows=[]
for celltype in sorted(obs.celltype.unique()):
 for trait in ['OA','Control']:
  for zone in (['WB','NWB'] if trait=='OA' else ['Control']):
   f=obs[(obs.trait==trait)&(obs.group==zone)]
   d=contrast(f,celltype,'CTSS')
   if len(d)>=(8 if trait=='OA' else 3):
    rows.append({'celltype':celltype,'trait':trait,'zone':zone,**paired(d.delta),
                 'deltas':';'.join(f'{row.sample}:{row.delta:.7g}' for row in d.itertuples())})
e=pd.DataFrame(rows)
e['BH_all_tests']=multipletests(e.Wilcoxon_exact,method='fdr_bh')[1]
e.to_csv(OUT/'singlecell_CTSS_withindonor_enrichment.csv',index=False)
print('WITHIN_DONOR_ENRICHMENT')
print(e.to_string(index=False))

# Unthresholded donor x zone x celltype pseudobulk (sizes and raw depth retained).
p=pd.read_csv(OUT/'singlecell_sample_celltype_pseudobulk_all.csv')
p['log_CTSS']=np.log1p(p.CTSS_mean_cp10k)
rows=[]
for zone in ['WB','NWB']:
 pooled=p[(p.zone==zone)|(p.trait=='Control')]
 for celltype,z in pooled.groupby('celltype'):
  oa=z[z.trait=='OA'].groupby('sample').log_CTSS.mean()
  ctrl=z[z.trait=='Control'].groupby('sample').log_CTSS.mean()
  if min(len(oa),len(ctrl))>=3:
   test=stats.mannwhitneyu(oa,ctrl,alternative='two-sided',method='exact')
   rows.append({'zone':zone,'celltype':celltype,'n_OA':len(oa),'n_Control':len(ctrl),
                'OA_median_logCP':np.median(oa),'Control_median_logCP':np.median(ctrl),
                'median_delta':np.median(oa)-np.median(ctrl),'exact_p':test.pvalue,
                'OA_values':oa.to_dict(),'Control_values':ctrl.to_dict()})
disease=pd.DataFrame(rows)
disease['BH_all_tests']=multipletests(disease.exact_p,method='fdr_bh')[1]
disease.to_csv(OUT/'singlecell_disease_vs_control.csv',index=False)
print('DISEASE')
print(disease.to_string(index=False))

rows=[]
for celltype in ['RegC','preFC','FC']:
 for gene in ['CTSS','MMP13','MMP3','MMP1','ADAMTS4','ADAMTS5']:
  for zone in ['WB','NWB']:
   d=contrast(obs[(obs.trait=='OA')&(obs.group==zone)],celltype,gene)
   if len(d)==8:
    rows.append({'celltype':celltype,'gene':gene,'zone':zone,**paired(d.delta),
                 'donor_deltas':d.set_index('sample').delta.to_dict()})
cat=pd.DataFrame(rows);cat['BH_all_tests']=multipletests(cat.Wilcoxon_exact,method='fdr_bh')[1]
cat.to_csv(OUT/'singlecell_catabolic_enrichment_pairs.csv',index=False)
print('CATABOLIC')
print(cat.to_string(index=False))

# Within-donor region contrasts in each cell type: NWB-WB; signed change.
rows=[]
for celltype,z in p[p.trait=='OA'].groupby('celltype'):
 w=z.pivot_table(index='sample',columns='zone',values=['log_CTSS','CTSS_detection_pct','mean_log_depth'])
 if set(['WB','NWB']).issubset(w['log_CTSS'].columns) and len(w)>=4:
  delta=w['log_CTSS']['NWB']-w['log_CTSS']['WB']
  base=paired(delta)
  base['delta_depth']=np.mean(w['mean_log_depth']['NWB']-w['mean_log_depth']['WB'])
  rows.append({'celltype':celltype,**base,'donor_deltas':delta.to_dict()})
r=pd.DataFrame(rows);r['BH_all_tests']=multipletests(r.Wilcoxon_exact,method='fdr_bh')[1]
r.to_csv(OUT/'singlecell_region_contrasts.csv',index=False)
print('REGION')
print(r.to_string(index=False))

# Composition metadata: sample donor's proportion, no conclusions beyond recovered cells.
c=obs.groupby(['new_ID','sample','trait','group','celltype']).size().rename('n').reset_index()
c['total']=c.groupby('new_ID').n.transform('sum');c['fraction']=c.n/c.total
c.to_csv(OUT/'singlecell_cell_composition.csv',index=False)
w=c.pivot_table(index=['new_ID','sample','trait','group','total'],columns='celltype',values='fraction').fillna(0).reset_index()
w.to_csv(OUT/'singlecell_composition_wide.csv',index=False)
print('COMPOSITION')
print(w[['new_ID','sample','trait','group','total','FC','RegC','preFC']].to_string(index=False))

# Aggregation must remain donor-celltype-zone. The use of n>=20 does not create cells p-values.
rows=[]
for celltype,z in obs.groupby('celltype'):
 base=z.groupby(['sample','group','trait']).agg(n=('CTSS','size'),x=('norm_CTSS','mean'),raw_x=('cp10k_CTSS','mean'),depth=('nCount_RNA','mean')).reset_index()
 base=base[base.n>=20].drop(columns='n')
 for gene in ['MMP13','MMP3','ADAMTS4','ADAMTS5','POSTN','FAP']:
  vals=z.groupby(['sample','group','trait']).agg(n=('CTSS','size'),y=('norm_'+gene,'mean'),raw_y=('cp10k_'+gene,'mean')).reset_index()
  vals=vals[vals.n>=20].drop(columns='n')
  m=base.merge(vals,on=['sample','group','trait'])
  if len(m)>=5 and m.raw_y.nunique()>1:
   a=stats.spearmanr(m.raw_x,m.raw_y);b=stats.spearmanr(m.x,m.y)
   # Within-donor centering isolates regional expression association.
   mm=m.copy()
   for v in ['x','y']:mm[v]=mm[v]-mm.groupby('sample')[v].transform('mean')
   partial=stats.spearmanr(mm.x,mm.y)
   rows.append({'celltype':celltype,'gene':gene,'n_donor_zones':len(m),
                'rho_raw':a.statistic,'p_raw':a.pvalue,'rho_depth_resid':b.statistic,
                'p_depth_resid':b.pvalue,'rho_within_donor':partial.statistic,'p_within_donor':partial.pvalue})
c=pd.DataFrame(rows)
c['BH_raw']=multipletests(c.p_raw,method='fdr_bh')[1]
c['BH_depth_resid']=multipletests(c.p_depth_resid,method='fdr_bh')[1]
c['BH_within_donor']=multipletests(c.p_within_donor,method='fdr_bh')[1]
c.to_csv(OUT/'singlecell_CTSS_markers_correlations.csv',index=False)
print('CORRELATIONS')
print(c.to_string(index=False))

# Directly show OA target types alongside dominant CTSS population and genuine FC marker.
pd.set_option('display.max_columns',100)
pd.set_option('display.width',300)
s=p.groupby(['trait','celltype'],observed=True).agg(n_donor_zones=('sample','nunique'),cells=('n_cells','sum'),
 CTSS_detect=('CTSS_detection_pct','mean'),CTSS_cp10k=('CTSS_mean_cp10k','mean'),
 MMP13_detect=('MMP13_detection_pct','mean'),MMP13_cp10k=('MMP13_mean_cp10k','mean'),
 MMP3_detect=('MMP3_detection_pct','mean'),ADAMTS4_detect=('ADAMTS4_detection_pct','mean'),
 ADAMTS5_detect=('ADAMTS5_detection_pct','mean')).reset_index()
s.to_csv(OUT/'singlecell_celltype_key_metrics.csv',index=False)
print('KEY CELLTYPE METRICS')
print(s.to_string(index=False))
print('COMPLETE_INFERENCE',len(obs),'cells',obs['sample'].nunique(),'donors')
