#!/usr/bin/env python3
"""Raw-count and normalized-expression localization in Krasnow Smart-seq2 lung cells."""
import sys
import numpy as np, pandas as pd
import anndata as ad
from scipy import stats
path,outprefix=sys.argv[1:3]
a=ad.read_h5ad(path,backed='r')
genes=['ADRB1','ADRB2','ADRB3','ACTA2','TAGLN','MYH11','CNN1','DES','ACTG2','GNAS','ADCY3','ADCY6','ADCY7','ADCY9','PRKACA']
rawvar=a.raw.var
genes=[g for g in genes if (rawvar.feature_name==g).sum()==1]
rawidx=rawvar.index[rawvar.feature_name.isin(genes)]
names=rawvar.loc[rawidx,'feature_name'].tolist()
raw=a.raw.X[:,rawvar.index.get_indexer(rawidx)].toarray()
raw=pd.DataFrame(raw,columns=names,index=a.obs_names)
# X is the curated normalized expression matrix; align by Ensembl ID.
xidx=a.var.index.get_indexer(rawidx)
norm=a.X[:,xidx].toarray(); norm=pd.DataFrame(norm,columns=names,index=a.obs_names)
obs=a.obs[['donor_id','free_annotation','cell_type','location','compartment','nReads','sample']].copy()
obs['donor_id']=obs.donor_id.astype(str); obs['free_annotation']=obs.free_annotation.astype(str)
cell=pd.concat([obs,raw.add_suffix('_raw'),norm.add_suffix('_normalized')],axis=1)
rows=[]
for ct,g in cell.groupby('free_annotation',observed=True):
    row={'cell_type':ct,'n_cells':len(g),'n_donors':g.donor_id.nunique(),'median_nReads':g.nReads.median(),'compartment':','.join(sorted(g.compartment.astype(str).unique()))}
    for gene in genes:
        row[f'{gene}_positive_cells']=int((g[f'{gene}_raw']>0).sum())
        row[f'{gene}_detection']=float((g[f'{gene}_raw']>0).mean())
        row[f'{gene}_mean_normalized']=float(g[f'{gene}_normalized'].mean())
        row[f'{gene}_pooled_counts_per_million_reads']=float(g[f'{gene}_raw'].sum()/g.nReads.sum()*1e6)
    rows.append(row)
ct=pd.DataFrame(rows).sort_values('ADRB2_mean_normalized',ascending=False)
ct.to_csv(outprefix+'_celltype_summary.csv',index=False)
pb=cell.groupby(['donor_id','free_annotation'],observed=True)[[f'{g}_raw' for g in genes]].sum().reset_index()
tot=cell.groupby(['donor_id','free_annotation'],observed=True).nReads.sum().reset_index(name='total_reads')
pb=pb.merge(tot,on=['donor_id','free_annotation'])
for gene in genes: pb[f'{gene}_counts_per_million_reads']=pb[f'{gene}_raw']/pb.total_reads*1e6
pb.to_csv(outprefix+'_donor_celltype_pseudobulk.csv',index=False)
asm=pb[pb.free_annotation=='Airway Smooth Muscle'].set_index('donor_id')
print('Airway smooth muscle donor pseudobulk:')
print(asm[[c for c in pb.columns if c.endswith('_per_million_reads')]].to_string())
print('\nCell types ranked by mean normalized ADRB2 (top 20):')
print(ct[['cell_type','n_cells','n_donors','ADRB2_positive_cells','ADRB2_detection','ADRB2_mean_normalized','ADRB1_detection','ADRB1_mean_normalized','ADRB3_detection']].head(20).to_string(index=False))
print('\nASM marker validation:')
marker_cols=['cell_type','n_cells']+[f'{g}_mean_normalized' for g in ['ACTA2','TAGLN','CNN1','DES','ACTG2','ADRB2','ADRB1'] if g in genes]
print(ct[ct.cell_type.isin(['Airway Smooth Muscle','Vascular Smooth Muscle','Pericyte','Alveolar Fibroblast','Adventitial Fibroblast'])][marker_cols].to_string(index=False))
comparators=['Vascular Smooth Muscle','Pericyte','Alveolar Fibroblast','Adventitial Fibroblast','Natural Killer','Capillary','Ciliated','Club']
contr=[]
for comp in comparators:
    other=pb[pb.free_annotation==comp].set_index('donor_id'); common=sorted(set(asm.index)&set(other.index))
    for gene in ['ADRB2','ADRB1','ADRB3']:
        x=np.log2(asm.loc[common,f'{gene}_counts_per_million_reads']+1); y=np.log2(other.loc[common,f'{gene}_counts_per_million_reads']+1); delta=x-y
        p=stats.ttest_1samp(delta,0).pvalue if len(common)>1 and not np.allclose(delta,0) else np.nan
        contr.append({'asm_vs':comp,'gene':gene,'n_donors':len(common),'mean_log2_CPMplus1_ASM':x.mean() if len(common) else np.nan,'mean_log2_CPMplus1_other':y.mean() if len(common) else np.nan,'mean_delta':delta.mean() if len(common) else np.nan,'paired_p':p,'donor_deltas':';'.join(map(str,delta.round(4)))})
pd.DataFrame(contr).to_csv(outprefix+'_ASM_contrasts.csv',index=False)
print('\nWithin-donor ASM contrasts:')
print(pd.DataFrame(contr).to_string(index=False))
print('\nASM exact row:')
print(ct[ct.cell_type=='Airway Smooth Muscle'].to_string(index=False))
print('\nADRB2 rank by mean normalized',int(ct.reset_index(drop=True).index[ct.reset_index(drop=True).cell_type=='Airway Smooth Muscle'][0])+1,'of',len(ct))
