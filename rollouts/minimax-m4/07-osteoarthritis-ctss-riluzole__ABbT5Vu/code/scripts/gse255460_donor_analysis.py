import anndata as ad,pandas as pd,numpy as np,itertools
from scipy import stats
out='/app/analysis/results'
a=ad.read_h5ad(out+'/GSE255460_clustered_subsample.h5ad')
b=ad.read_h5ad(out+'/GSE255460_cluster8_subclustered.h5ad')
t=ad.read_h5ad(out+'/GSE255460_allcells_target_counts.h5ad')
# annotations
state_map={'0':'chondrocyte_homeostatic','1':'chondrocyte_homeostatic','2':'chondrocyte_homeostatic','3':'chondrocyte_fibrocartilage','4':'chondrocyte_homeostatic','5':'chondrocyte_hypertrophic','6':'chondrocyte_homeostatic','7':'chondrocyte_activated_MMP3'}
ann=pd.Series(index=a.obs_names,dtype=object)
for c in state_map: ann[a.obs['leiden']==c]=state_map[c]
sub=b.obs['subcluster'].astype(str)
submap={'7':'macrophage_monocyte','10':'macrophage_monocyte','11':'macrophage_monocyte','12':'macrophage_monocyte','3':'endothelial','4':'pericyte_smooth_muscle','5':'pericyte_smooth_muscle','9':'fibroblast_stromal','2':'T_or_other_immune','0':'other_nonchondrocyte','1':'other_nonchondrocyte','6':'other_nonchondrocyte','8':'macrophage_monocyte'}
ann.loc[sub.index]=sub.map(submap)
a.obs['state']=ann; a.obs['broad_type']=np.where(a.obs['state'].str.startswith('chondrocyte'),'chondrocyte',a.obs['state'])
a.obs[['state','broad_type']].to_csv(out+'/GSE255460_subsample_annotations.tsv',sep='\t')
print('state counts'); print(a.obs['state'].value_counts().to_string())
# raw CTSS counts and full-library totals for subsample cells
ctss_id=t.var_names[t.var.symbol.astype(str).eq('CTSS')][0]
raw=t[a.obs_names,ctss_id].X.toarray().ravel().astype(float)
meta=a.obs.copy(); meta['CTSS_count']=raw; meta['CTSS_detect']=raw>0; meta['CTSS_log1p']=np.asarray(a[:,a.var.symbol.astype(str).eq('CTSS').values].X.toarray()).ravel()
# donor-level pseudobulk helper
def pb(df,groups):
 g=df.groupby(groups,observed=True).agg(CTSS_count=('CTSS_count','sum'),library_total=('total_counts','sum'),n_cells=('CTSS_count','size'),detected=('CTSS_detect','sum')).reset_index()
 g['CPM']=1e6*g.CTSS_count/g.library_total; g['log2CPM1']=np.log2(g.CPM+1); g['detect_fraction']=g.detected/g.n_cells
 return g
def exact_two_group(values,labels):
 vals=np.asarray(values,float); lab=np.asarray(labels); a1=vals[lab=='OA']; a0=vals[lab=='Control']; obs=a1.mean()-a0.mean(); pool=np.r_[a1,a0]; n1=len(a1); diffs=[]
 for idx in itertools.combinations(range(len(pool)),n1):
  m=np.zeros(len(pool),bool); m[list(idx)]=True; diffs.append(pool[m].mean()-pool[~m].mean())
 diffs=np.asarray(diffs); return obs,(np.abs(diffs)>=abs(obs)-1e-12).mean()
def signflip(d):
 d=np.asarray(d,float); obs=d.mean(); p=(np.abs(np.array([sum((1 if bits[i] else -1)*d[i] for i in range(len(d))) for bits in itertools.product([0,1],repeat=len(d))])/len(d))>=abs(obs)-1e-12).mean(); return obs,p
# all cells and chondrocytes by donor
res=[]
for name,df in [('all_cells',meta),('chondrocytes',meta[meta.broad_type=='chondrocyte']),('macrophages',meta[meta.broad_type=='macrophage_monocyte'])]:
 g=pb(df,['donor','condition']); g.to_csv(out+f'/GSE255460_{name}_donor_CTSS.tsv',sep='\t',index=False)
 x=g[g.condition=='OA'].log2CPM1; y=g[g.condition=='Control'].log2CPM1
 row={'cell_set':name,'n_OA_donors':len(x),'n_control_donors':len(y),'OA_mean_log2CPM1':x.mean(),'control_mean_log2CPM1':y.mean(),'difference':x.mean()-y.mean()}
 if len(x) and len(y):
  row.update({'exact_permutation_p':exact_two_group(g.log2CPM1,g.condition)[1],'mannwhitney_p':stats.mannwhitneyu(x,y,alternative='two-sided').pvalue,'welch_p':stats.ttest_ind(x,y,equal_var=False).pvalue})
 res.append(row); print('\nOA vs control',name); print(g.to_string(index=False))
pd.DataFrame(res).to_csv(out+'/GSE255460_OA_vs_control_CTSS.tsv',sep='\t',index=False); print('\nOA vs control summary'); print(pd.DataFrame(res).to_string(index=False))
# paired WB vs NWB within OA donors
rows=[]
for name,df in [('all_cells',meta),('chondrocytes',meta[meta.broad_type=='chondrocyte']),('macrophages',meta[meta.broad_type=='macrophage_monocyte'])]:
 g=pb(df[df.condition=='OA'],['donor','site']); piv=g.pivot(index='donor',columns='site',values='log2CPM1').dropna(); d=piv['WB']-piv['NWB']
 rows.append({'cell_set':name,'n_donors':len(d),'WB_mean':piv.WB.mean(),'NWB_mean':piv.NWB.mean(),'WB_minus_NWB':d.mean(),'paired_t_p':stats.ttest_rel(piv.WB,piv.NWB).pvalue if len(d)>1 else np.nan,'wilcoxon_p':stats.wilcoxon(d).pvalue if len(d)>1 else np.nan,'signflip_p':signflip(d)[1] if len(d)>1 else np.nan})
 print('\nWB vs NWB',name); print(g.to_string(index=False))
pd.DataFrame(rows).to_csv(out+'/GSE255460_WB_vs_NWB_CTSS.tsv',sep='\t',index=False); print('\nWB vs NWB summary'); print(pd.DataFrame(rows).to_string(index=False))
# cell type enrichment, donor pseudobulk, require >=5 cells
g=pb(meta,['donor','condition','broad_type']); g=g[g.n_cells>=5]; g.to_csv(out+'/GSE255460_donor_celltype_CTSS.tsv',sep='\t',index=False)
piv=g.pivot(index='donor',columns='broad_type',values='log2CPM1')
rows=[]
for typ in ['macrophage_monocyte','endothelial','pericyte_smooth_muscle','fibroblast_stromal','T_or_other_immune','other_nonchondrocyte']:
 if typ not in piv or 'chondrocyte' not in piv: continue
 q=piv[['chondrocyte',typ]].dropna(); d=q[typ]-q.chondrocyte
 if len(q)<3: continue
 rows.append({'comparison':f'{typ} - chondrocyte','n_donors':len(d),'mean_difference_log2CPM1':d.mean(),'median_difference':d.median(),'paired_t_p':stats.ttest_rel(q[typ],q.chondrocyte).pvalue,'wilcoxon_p':stats.wilcoxon(d).pvalue,'signflip_p':signflip(d)[1]})
print('\ncell type vs chondrocyte'); print(pd.DataFrame(rows).to_string(index=False)); pd.DataFrame(rows).to_csv(out+'/GSE255460_celltype_vs_chondrocyte_CTSS.tsv',sep='\t',index=False)
print('\ncelltype CTSS summary'); print(g.groupby('broad_type').agg(n_donor_groups=('donor','size'),median_cells=('n_cells','median'),mean_log2CPM1=('log2CPM1','mean'),median_log2CPM1=('log2CPM1','median'),mean_detect=('detect_fraction','mean')).to_string())
# chondrocyte state enrichment vs homeostatic
g=pb(meta[meta.broad_type=='chondrocyte'],['donor','condition','state']); g=g[g.n_cells>=20]; g.to_csv(out+'/GSE255460_donor_state_CTSS.tsv',sep='\t',index=False)
piv=g.pivot(index='donor',columns='state',values='log2CPM1'); rows=[]
for st in ['chondrocyte_fibrocartilage','chondrocyte_hypertrophic','chondrocyte_activated_MMP3']:
 if st not in piv: continue
 q=piv[['chondrocyte_homeostatic',st]].dropna(); d=q[st]-q.chondrocyte_homeostatic
 rows.append({'comparison':f'{st} - homeostatic','n_donors':len(d),'donors':','.join(q.index),'mean_difference_log2CPM1':d.mean() if len(d) else np.nan,'paired_t_p':stats.ttest_rel(q[st],q.chondrocyte_homeostatic).pvalue if len(d)>1 else np.nan,'signflip_p':signflip(d)[1] if len(d)>1 else np.nan})
print('\nstate vs homeostatic'); print(pd.DataFrame(rows).to_string(index=False)); pd.DataFrame(rows).to_csv(out+'/GSE255460_state_vs_homeostatic_CTSS.tsv',sep='\t',index=False)
# data-driven catabolic score among chondrocytes, excludes CTSS
symbols=a.var.symbol.astype(str).values; idx={s:i for i,s in enumerate(symbols)}
cat=['MMP13','ADAMTS5','ADAMTS4','MMP1','MMP3','IL1B','CXCL8','CCL2','PTGS2','NOS2','TNFAIP6','LIF','OSM','CXCL1','CXCL2']
ch=a[meta.broad_type=='chondrocyte'].copy(); vals=np.column_stack([np.asarray(ch[:,idx[g]].X.toarray()).ravel() for g in cat]); z=(vals-vals.mean(0))/vals.std(0,ddof=1); ch.obs['catabolic_score']=z.mean(1); ch.obs['CTSS_log1p']=np.asarray(ch[:,idx['CTSS']].X.toarray()).ravel(); ch.obs['CTSS_detect']=ch.obs.CTSS_log1p>0
rows=[]
for donor,g in ch.obs.groupby('donor',observed=True):
 q1,q3=g.catabolic_score.quantile([.25,.75]); hi=g[g.catabolic_score>=q3]; lo=g[g.catabolic_score<=q1]
 rows.append({'donor':donor,'n_high':len(hi),'n_low':len(lo),'high_CTSS_mean_log1p':hi.CTSS_log1p.mean(),'low_CTSS_mean_log1p':lo.CTSS_log1p.mean(),'difference':hi.CTSS_log1p.mean()-lo.CTSS_log1p.mean(),'high_detect':hi.CTSS_detect.mean(),'low_detect':lo.CTSS_detect.mean(),'spearman_rho':stats.spearmanr(g.catabolic_score,g.CTSS_log1p).statistic})
r=pd.DataFrame(rows); r.to_csv(out+'/GSE255460_chondrocyte_catabolic_CTSS_by_donor.tsv',sep='\t',index=False)
print('\ncatabolic high vs low by donor'); print(r.to_string(index=False))
d=r.difference; print('mean difference',d.mean(),'median',d.median(),'paired t p',stats.ttest_rel(r.high_CTSS_mean_log1p,r.low_CTSS_mean_log1p).pvalue,'wilcoxon p',stats.wilcoxon(d).pvalue,'signflip p',signflip(d)[1])
print('within-donor Spearman rho mean',r.spearman_rho.mean(),'median',r.spearman_rho.median(),'range',r.spearman_rho.min(),r.spearman_rho.max())
# donor-level means correlation
m=ch.obs.groupby('donor',observed=True).agg(CTSS=('CTSS_log1p','mean'),catabolic=('catabolic_score','mean'),n=('CTSS_log1p','size')).reset_index(); print('\ndonor mean correlation',stats.spearmanr(m.CTSS,m.catabolic),stats.pearsonr(m.CTSS,m.catabolic)); m.to_csv(out+'/GSE255460_chondrocyte_donor_means.tsv',sep='\t',index=False)
