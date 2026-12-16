#!/usr/bin/env python3
"""Paired analysis of the GSE52778 human airway smooth-muscle FPKM matrix."""
import sys, json
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
path, mapping_path, outprefix = sys.argv[1:4]
d=pd.read_csv(path,sep=r'\s+')
mapping=json.load(open(mapping_path))
meta=pd.DataFrame(mapping)
meta['matrix_column']=[next(c for c in d.columns if c.endswith('_'+ll)) for ll in meta['ll']]
samples=meta['matrix_column'].tolist()
expr=d[samples].copy(); expr.index=d['gene_short_name']
# Collapse duplicate symbols by sum (the matrix is already gene-level; this is defensive).
expr=expr.groupby(level=0).sum()
logexpr=np.log2(expr+0.1)
donors=sorted(meta.donor.unique())
def group_columns(treatment):
    return [meta[(meta.donor==donor)&(meta.treatment==treatment)].matrix_column.iloc[0] for donor in donors]
grouped={t:logexpr[group_columns(t)].to_numpy() for t in meta.treatment.unique()}
def vals(treatment,gene):
    return logexpr.loc[gene,group_columns(treatment)].to_numpy()
def paired(gene,a,b):
    xa=vals(a,gene); xb=vals(b,gene); delta=xa-xb
    if np.allclose(delta,0): return np.nan,np.nan,np.mean(delta)
    t,p=stats.ttest_1samp(delta,0)
    return t,p,np.mean(delta)
# Unfiltered and expressed-gene paired tests
delta=grouped['Albuterol']-grouped['Untreated']
t,p=stats.ttest_1samp(delta,0,axis=1)
res=list(zip(logexpr.index,t,p,delta.mean(axis=1),expr.mean(axis=1).to_numpy()))
r=pd.DataFrame(res,columns=['gene','t','p','mean_log2FC_albuterol_vs_untreated','mean_FPKM_all'])
r['q_BH']=multipletests(r.p.fillna(1),method='fdr_bh')[1]
r=r.sort_values('p')
r.to_csv(outprefix+'_albuterol_vs_untreated_all_genes.csv',index=False)
# Summary
print('genes',len(r),'expressed mean FPKM>=1',int((r.mean_FPKM_all>=1).sum()))
for cutoff in [0.05,0.01]:
    x=r[(r.mean_FPKM_all>=1)&(r.q_BH<cutoff)]
    print('BH q<',cutoff,'mean FPKM>=1',len(x),'up',int((x.mean_log2FC_albuterol_vs_untreated>0).sum()),'down',int((x.mean_log2FC_albuterol_vs_untreated<0).sum()))
print('\nTop 30 by paired p (mean FPKM>=1):')
print(r[r.mean_FPKM_all>=1].head(30).to_string(index=False))
print('\nSelected genes:')
sel=['ADRB2','ADRB1','ADRB3','GNAS','ADCY3','ADCY6','ADCY7','ADCY9','PRKACA','PDE4A','PDE4B','PDE4D','FOS','JUN','NR4A1','NR4A2','NR4A3','DUSP1','CREM','ATF3']
for g in sel:
    if g in logexpr.index:
        u=vals('Untreated',g); a=vals('Albuterol',g); dx=vals('Dexamethasone',g); c=vals('Albuterol_Dexamethasone',g)
        t,p,lfc=paired(g,'Albuterol','Untreated')
        print(g,'mean_untreated_FPKM',np.mean([expr.loc[g,meta[(meta.donor==donor)&(meta.treatment=='Untreated')].matrix_column.iloc[0]] for donor in donors]),
              'alb_log2FC',lfc,'paired_p',p,'untreated_log2',np.round(u,3).tolist(),'alb_log2',np.round(a,3).tolist(),'dex_log2',np.round(dx,3).tolist(),'combo_log2',np.round(c,3).tolist())
# ADRB subtype detection
print('\nADRB subtype FPKM by sample:')
print(expr.loc[[g for g in ['ADRB1','ADRB2','ADRB3'] if g in expr.index],samples].to_string())
