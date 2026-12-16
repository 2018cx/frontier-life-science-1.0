#!/usr/bin/env python3
"""Donor-aware single-cell analysis of TNIK in IPF and control lung (GSE135893)."""
import os,json,warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
RAW='/app/data/raw/geo'; TAB='/app/analysis/tables'; LOG='/app/analysis/logs'
counts=pd.read_csv(f'{RAW}/GSE135893_panel_counts.tsv',sep='\t')
bar=pd.read_csv(f'{RAW}/GSE135893_barcodes.tsv.gz',sep='\t',header=None,names=['barcode'])
bar['col']=np.arange(1,len(bar)+1)
meta=pd.read_csv(f'{RAW}/GSE135893_IPF_metadata.csv.gz').rename(columns={'Unnamed: 0':'barcode'})
wide=counts.pivot(index='col',columns='gene',values='count').reindex(bar.col).fillna(0).astype(int)
wide.index=bar.barcode.values
meta=meta.set_index('barcode').join(wide,how='left')
assert meta[counts.gene.unique()].notna().all().all()
meta=meta[meta.Diagnosis.isin(['IPF','Control'])].copy()
genes=['TNIK','COL1A1','COL1A2','COL3A1','ACTA2','CTGF','FN1','POSTN','CTHRC1','HAS1','FAP','PDGFRA','TAGLN']
for g in genes: meta[g+'_cp10k']=1e4*meta[g]/meta.nCount_RNA
meta['TNIK_log1p_cp10k']=np.log1p(meta.TNIK_cp10k)
meta.reset_index().to_csv(f'{TAB}/GSE135893_IPF_control_cell_panel.tsv.gz',sep='\t',index=False)

def welch(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float); t,p=stats.ttest_ind(x,y,equal_var=False); d=x.mean()-y.mean(); vx=x.var(ddof=1)/len(x); vy=y.var(ddof=1)/len(y); se=np.sqrt(vx+vy); df=(vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1)); crit=stats.t.ppf(.975,df)
    return dict(n_treatment=len(x),n_reference=len(y),mean_treatment=x.mean(),mean_reference=y.mean(),difference=d,ci95_low=d-crit*se,ci95_high=d+crit*se,t=t,df=df,p=p)
def paired(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float); d=x-y; t,p=stats.ttest_rel(x,y); se=d.std(ddof=1)/np.sqrt(len(d)); crit=stats.t.ppf(.975,len(d)-1)
    return dict(n_pairs=len(d),mean_treatment=x.mean(),mean_reference=y.mean(),difference=d.mean(),ci95_low=d.mean()-crit*se,ci95_high=d.mean()+crit*se,t=t,df=len(d)-1,p=p)

# Descriptive cell-type localization, with donor counts to make sparsity visible.
desc=meta.groupby(['population','celltype']).agg(cells=('TNIK','size'),donors=('Sample_Name','nunique'),TNIK_positive_cells=('TNIK',lambda x:int((x>0).sum())),mean_TNIK_cp10k=('TNIK_cp10k','mean'),mean_TNIK_log1p_cp10k=('TNIK_log1p_cp10k','mean')).reset_index()
desc['TNIK_positive_fraction']=desc.TNIK_positive_cells/desc.cells
desc.to_csv(f'{TAB}/GSE135893_TNIK_celltype_description.tsv',sep='\t',index=False)

# Donor x cell-state pseudobulk. Counts and total UMIs are summed before normalization.
def pseudobulk(mask):
    x=meta[mask].copy()
    agg=x.groupby(['Sample_Name','Diagnosis','celltype']).agg(n_cells=('TNIK','size'),total_umi=('nCount_RNA','sum'),**{g:(g,'sum') for g in genes}).reset_index()
    for g in genes: agg[g+'_cp10k']=1e4*agg[g]/agg.total_umi; agg[g+'_log1p_cp10k']=np.log1p(agg[g+'_cp10k'])
    return agg
mes=pseudobulk(meta.population=='Mesenchymal'); mes.to_csv(f'{TAB}/GSE135893_mesenchymal_donor_cellstate_pseudobulk.tsv',sep='\t',index=False)
# All mesenchymal cells collapsed to one value per donor.
allmes=meta[meta.population=='Mesenchymal'].groupby(['Sample_Name','Diagnosis']).agg(n_cells=('TNIK','size'),total_umi=('nCount_RNA','sum'),TNIK=('TNIK','sum')).reset_index()
allmes['TNIK_cp10k']=1e4*allmes.TNIK/allmes.total_umi; allmes['TNIK_log1p_cp10k']=np.log1p(allmes.TNIK_cp10k)
allmes.to_csv(f'{TAB}/GSE135893_all_mesenchymal_donor_pseudobulk.tsv',sep='\t',index=False)

results=[]
def add(label,contrast,res,**kw): results.append(dict(label=label,contrast=contrast,**res,**kw))
for state in ['All mesenchymal','Myofibroblasts','Fibroblasts','PLIN2+ Fibroblasts','Smooth Muscle Cells']:
    if state=='All mesenchymal': x=allmes
    else: x=mes[(mes.celltype==state)&(mes.n_cells>=5)]
    a=x[x.Diagnosis=='IPF']; b=x[x.Diagnosis=='Control']
    if len(a)>=3 and len(b)>=3:
        r=welch(a.TNIK_log1p_cp10k,b.TNIK_log1p_cp10k); add('GSE135893',f'IPF_vs_Control_{state}',r,ipf_cells=int(a.n_cells.sum()),control_cells=int(b.n_cells.sum()))

# Activated versus less-activated states, paired by donor and requiring >=5 cells/state.
for diagnosis in ['IPF','Control']:
    dm=mes[(mes.Diagnosis==diagnosis)&(mes.n_cells>=5)]
    for activated,reference in [('Myofibroblasts','Fibroblasts'),('Myofibroblasts','PLIN2+ Fibroblasts')]:
        p=dm[dm.celltype.isin([activated,reference])].pivot(index='Sample_Name',columns='celltype',values='TNIK_log1p_cp10k').dropna()
        if len(p)>=3 and activated in p and reference in p:
            add('GSE135893',f'{diagnosis}_{activated}_vs_{reference}_paired',paired(p[activated],p[reference]),donors=','.join(p.index))
            for g in ['ACTA2','COL1A1','COL1A2','COL3A1','CTGF','POSTN','CTHRC1']:
                q=dm[dm.celltype.isin([activated,reference])].pivot(index='Sample_Name',columns='celltype',values=g+'_log1p_cp10k').dropna()
                if len(q)>=3 and activated in q and reference in q: add('GSE135893_positive_control',f'{diagnosis}_{activated}_vs_{reference}_{g}_paired',paired(q[activated],q[reference]),gene=g,donors=','.join(q.index))

# Difference-in-differences: is the myofibroblast-minus-fibroblast TNIK response larger in IPF?
state=mes[(mes.n_cells>=5)&(mes.celltype.isin(['Myofibroblasts','Fibroblasts']))].pivot(index=['Sample_Name','Diagnosis'],columns='celltype',values='TNIK_log1p_cp10k').dropna().reset_index()
state['response']=state.Myofibroblasts-state.Fibroblasts
add('GSE135893','IPF_vs_Control_myofibroblast_minus_fibroblast_response',welch(state[state.Diagnosis=='IPF'].response,state[state.Diagnosis=='Control'].response),ipf_donors=','.join(state[state.Diagnosis=='IPF'].Sample_Name),control_donors=','.join(state[state.Diagnosis=='Control'].Sample_Name))

# Correlation of donor-state pseudobulk TNIK with an activation score, excluding the target from the score.
act=['ACTA2','COL1A1','COL1A2','COL3A1','CTGF','POSTN','CTHRC1']
mes['activation_score']=mes[[g+'_log1p_cp10k' for g in act]].mean(axis=1)
for diagnosis in ['IPF','Control']:
    x=mes[(mes.Diagnosis==diagnosis)&(mes.n_cells>=5)]
    if len(x)>=5:
        r,p=stats.spearmanr(x.TNIK_log1p_cp10k,x.activation_score); add('GSE135893',f'{diagnosis}_mesenchymal_state_TNIK_vs_activation_score',dict(n=len(x),spearman_rho=r,p=p),states=','.join(sorted(x.celltype.unique())))
res=pd.DataFrame(results); res.to_csv(f'{TAB}/GSE135893_donor_aware_results.tsv',sep='\t',index=False)
target_rows=res.label=='GSE135893'
res.loc[target_rows,'padj_target_family']=multipletests(res.loc[target_rows,'p'].astype(float),method='fdr_bh')[1]
res.to_csv(f'{TAB}/GSE135893_donor_aware_results.tsv',sep='\t',index=False)
json.dump(results,open(f'{LOG}/GSE135893_donor_aware_results.json','w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o))
print('cells',len(meta),'donors',meta.Sample_Name.nunique()); print('\nCELL TYPES'); print(desc.sort_values('mean_TNIK_cp10k',ascending=False).to_string(index=False)); print('\nRESULTS'); print(res.to_string(index=False))
