#!/usr/bin/env python3
"""Raw-count localization analysis for the Krasnow normal human lung 10x data."""
import sys, json
import numpy as np, pandas as pd
import anndata as ad
from scipy import stats
path,outprefix=sys.argv[1:3]
a=ad.read_h5ad(path,backed='r')
genes=['ADRB1','ADRB2','ADRB3','ACTA2','TAGLN','MYH11','CNN1','DES','ACTG2','GNAS','ADCY3','ADCY6','ADCY7','ADCY9','PRKACA']
var=a.raw.var
idx=var.index[var.feature_name.isin(genes)]
names=var.loc[idx,'feature_name'].tolist()
counts=a.raw.X[:,var.index.get_indexer(idx)].toarray()
counts=pd.DataFrame(counts,columns=names,index=a.obs_names)
obs=a.obs[['donor_id','free_annotation','cell_type','location','compartment','nUMI','sample']].copy()
obs['donor_id']=obs.donor_id.astype(str); obs['free_annotation']=obs.free_annotation.astype(str)
# Validate supplied nUMI against raw-count row sums on a deterministic sample.
check=a.raw.X[:500,:].toarray().sum(axis=1)
print('nUMI/raw-sum correlation first 500 cells',np.corrcoef(check,obs.nUMI.iloc[:500])[0,1], 'max_abs_diff',np.abs(check-obs.nUMI.iloc[:500]).max())
# Cell-level summaries pooled across donors.
cell=pd.concat([obs,counts],axis=1)
rows=[]
for ct,g in cell.groupby('free_annotation',observed=True):
    row={'cell_type':ct,'n_cells':len(g),'n_donors':g.donor_id.nunique(),'median_nUMI':g.nUMI.median(),'compartment':','.join(sorted(g.compartment.astype(str).unique()))}
    for gene in names:
        row[f'{gene}_positive_cells']=int((g[gene]>0).sum())
        row[f'{gene}_detection']=float((g[gene]>0).mean())
        row[f'{gene}_mean_raw_count']=float(g[gene].mean())
        row[f'{gene}_pooled_CPM']=float(g[gene].sum()/g.nUMI.sum()*1e6)
    rows.append(row)
ct=pd.DataFrame(rows).sort_values('ADRB2_pooled_CPM',ascending=False)
ct.to_csv(outprefix+'_celltype_summary.csv',index=False)
# Donor x cell-type pseudobulk CPM.
pb=cell.groupby(['donor_id','free_annotation'],observed=True)[names].sum().reset_index()
tot=cell.groupby(['donor_id','free_annotation'],observed=True).nUMI.sum().reset_index(name='total_UMI')
pb=pb.merge(tot,on=['donor_id','free_annotation'])
for gene in names: pb[f'{gene}_CPM']=pb[gene]/pb.total_UMI*1e6
pb.to_csv(outprefix+'_donor_celltype_pseudobulk.csv',index=False)
# ASM donor values and within-donor comparisons.
asm=pb[pb.free_annotation=='Airway Smooth Muscle'].set_index('donor_id')
print('\nAirway smooth muscle donor pseudobulk:')
print(asm[[c for c in pb.columns if c.endswith('_CPM')]].to_string())
print('\nCell types ranked by pooled ADRB2 CPM (top 20):')
print(ct[['cell_type','n_cells','n_donors','ADRB2_positive_cells','ADRB2_detection','ADRB2_pooled_CPM','ADRB1_detection','ADRB3_detection']].head(20).to_string(index=False))
print('\nASM marker validation:')
print(ct[ct.cell_type.isin(['Airway Smooth Muscle','Vascular Smooth Muscle','Pericyte','Alveolar Fibroblast','Adventitial Fibroblast'])][['cell_type','n_cells','ACTA2_pooled_CPM','TAGLN_pooled_CPM','MYH11_pooled_CPM','CNN1_pooled_CPM','DES_pooled_CPM','ACTG2_pooled_CPM','ADRB2_pooled_CPM']].to_string(index=False))
# Paired donor contrasts where both groups exist.
comparators=['Vascular Smooth Muscle','Pericyte','Alveolar Fibroblast','Adventitial Fibroblast','Macrophage','Capillary','Ciliated','Club']
contr=[]
for comp in comparators:
    other=pb[pb.free_annotation==comp].set_index('donor_id')
    common=sorted(set(asm.index)&set(other.index))
    for gene in ['ADRB2','ADRB1','ADRB3']:
        x=np.log2(asm.loc[common,f'{gene}_CPM']+1); y=np.log2(other.loc[common,f'{gene}_CPM']+1)
        delta=x-y
        p=stats.ttest_1samp(delta,0).pvalue if len(common)>1 and not np.allclose(delta,0) else np.nan
        contr.append({'asm_vs':comp,'gene':gene,'n_donors':len(common),'mean_log2_CPMplus1_ASM':x.mean() if len(common) else np.nan,'mean_log2_CPMplus1_other':y.mean() if len(common) else np.nan,'mean_delta':delta.mean() if len(common) else np.nan,'paired_p':p,'donor_deltas':';'.join(map(str,delta.round(4)))})
pd.DataFrame(contr).to_csv(outprefix+'_ASM_contrasts.csv',index=False)
print('\nWithin-donor ASM contrasts:')
print(pd.DataFrame(contr).to_string(index=False))
# All cells pooled descriptive counts.
print('\nPooled all-cell counts:')
for gene in ['ADRB1','ADRB2','ADRB3']:
    print(gene,'positive',int((cell[gene]>0).sum()),'of',len(cell),'detection',float((cell[gene]>0).mean()),'pooled_CPM',float(cell[gene].sum()/cell.nUMI.sum()*1e6))
