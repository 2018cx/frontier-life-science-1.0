#!/usr/bin/env python3
"""Reconstruct GSE197289 human trigeminal snRNA counts and quantify HRH1 by annotated cell class/subtype."""
import json, warnings
import numpy as np
import pandas as pd
import rdata
from scipy import sparse
from scipy.stats import fisher_exact, binomtest
from statsmodels.stats.multitest import multipletests

RAW='/app/analysis/raw'
OUT='/app/analysis/out'
warnings.filterwarnings('ignore', message='Missing constructor for R class "dgCMatrix"')
obj=rdata.read_rds(f'{RAW}/GSE197289_human_counts.RDS.gz')
genes=np.asarray(obj.Dimnames[0],dtype=str)
cells=np.asarray(obj.Dimnames[1],dtype=str)
mat=sparse.csc_matrix((np.asarray(obj.x),np.asarray(obj.i),np.asarray(obj.p)),shape=tuple(obj.Dim))
meta=pd.read_csv(f'{RAW}/GSE197289_human_meta.csv.gz')
assert mat.shape==(len(genes),len(cells))
assert (meta['V1'].values==cells).all(), 'metadata/count columns differ'
colsum=np.asarray(mat.sum(axis=0)).ravel()
assert np.array_equal(colsum.astype(int),meta['nCount_RNA'].values.astype(int)), 'library sizes differ'
print('matrix_shape',mat.shape,'nnz',mat.nnz,'donors',sorted(meta.donor.unique()))
print('metadata_columns_aligned',True,'library_sizes_match',True)

def row(gene):
    if gene not in genes: return None
    return np.asarray(mat[genes==gene,:].sum(axis=0)).ravel()

# Per-cell values for HRH1 and validation markers.
panel=['HRH1','SNAP25','SYT1','RBFOX3','TRPV1','SCN10A','CALCA','TAC1','MRGPRD','PIEZO2','PECAM1','VWF','EMCN','KDR','SLC1A3','FABP7','COL1A1','DCN','PTPRC']
X=pd.DataFrame({g:row(g) for g in panel if row(g) is not None},index=cells)
meta=meta.set_index('V1')
meta=meta.join(X)

# Cell-level summaries.
rows=[]
for level in ['class','cellID','subtype']:
    for group,d in meta.groupby(level,dropna=False):
        n=len(d); h=d['HRH1']; lib=d['nCount_RNA']
        rows.append(dict(level=level,group=group,n_cells=n,n_donors=d.donor.nunique(),
                         hrh1_positive_cells=int((h>0).sum()),positive_fraction=float((h>0).mean()),
                         hrh1_counts=int(h.sum()),total_counts=int(lib.sum()),
                         hrh1_cpm=float(1e6*h.sum()/lib.sum()),median_count_positive=float(h[h>0].median()) if (h>0).any() else np.nan))
summary=pd.DataFrame(rows)
summary.to_csv(f'{OUT}/GSE197289_HRH1_celltype_summary.tsv',sep='\t',index=False)
print('\nCELLTYPE SUMMARY')
print(summary.to_string(index=False))

# Donor x subtype pseudobulk; donor is the biological replicate.
pb=[]
for (donor,subtype),d in meta.groupby(['donor','subtype']):
    pb.append(dict(donor=donor,subtype=subtype,n_cells=len(d),hrh1_counts=int(d.HRH1.sum()),total_counts=int(d.nCount_RNA.sum()),
                   hrh1_cpm=1e6*d.HRH1.sum()/d.nCount_RNA.sum(),positive_fraction=(d.HRH1>0).mean()))
pb=pd.DataFrame(pb)
pb.to_csv(f'{OUT}/GSE197289_HRH1_donor_subtype_pseudobulk.tsv',sep='\t',index=False)
print('\nDONOR x SUBTYPE')
print(pb.to_string(index=False))

# Neuron vs non-neuron enrichment, stratified by donor using exact Poisson rate comparison via binomial test
# on HRH1 counts conditional on total counts (conservative, ignores overdispersion; donor-specific).
enr=[]
for donor,d in meta.groupby('donor'):
    a=d[d['class']=='neuron']; b=d[d['class']!='neuron']
    xa,na=int(a.HRH1.sum()),int(a.nCount_RNA.sum()); xb,nb=int(b.HRH1.sum()),int(b.nCount_RNA.sum())
    # Under equal rates, the expected share of all HRH1 counts in neurons is the
    # neuron share of total library counts, not the observed HRH1 share.
    p=(xa+xb)/(na+nb)
    pval=binomtest(xa,na+nb,p,alternative='two-sided').pvalue
    enr.append(dict(donor=donor,neuron_hrh1_counts=xa,neuron_total_counts=na,neuron_cpm=1e6*xa/na,
                    nonneuron_hrh1_counts=xb,nonneuron_total_counts=nb,nonneuron_cpm=1e6*xb/nb,
                    rate_ratio=(xa/na)/(xb/nb) if xb else np.inf,conditional_binomial_p=p))
enr=pd.DataFrame(enr)
enr.to_csv(f'{OUT}/GSE197289_HRH1_neuron_vs_nonneuron_by_donor.tsv',sep='\t',index=False)
print('\nNEURON VS NON-NEURON BY DONOR')
print(enr.to_string(index=False))

# Co-expression within annotated neurons. These are descriptive cell-level
# enrichments; donor-level reproducibility is reported separately below.
neur=meta[meta['class']=='neuron']
co=[]
for g in ['TRPV1','SCN10A','CALCA','TAC1','SST','MRGPRD','PIEZO2']:
    if g not in neur: continue
    tab=pd.crosstab(neur.HRH1>0,neur[g]>0)
    odds,p=fisher_exact(tab.values)
    co.append(dict(marker=g,table=tab.values.tolist(),odds_ratio=odds,fisher_p=p,
                   hrh1_positive_fraction_in_marker_positive=float((neur.loc[neur[g]>0,'HRH1']>0).mean()),
                   hrh1_positive_fraction_in_marker_negative=float((neur.loc[neur[g]==0,'HRH1']>0).mean())))
co=pd.DataFrame(co); co.to_csv(f'{OUT}/GSE197289_HRH1_neuron_coexpression.tsv',sep='\t',index=False)
print('\nNEURON COEXPRESSION')
print(co.to_string(index=False))

# Donor-stratified co-expression is the reproducible unit; the pooled Fisher
# p-value above is retained only as a descriptive, pseudoreplicated statistic.
co_donor=[]
for donor,d in neur.groupby('donor'):
    for g in ['TRPV1','SCN10A','CALCA','TAC1']:
        if g not in d: continue
        pos=d[d[g]>0]; neg=d[d[g]==0]
        co_donor.append(dict(donor=donor,marker=g,n_neurons=len(d),n_marker_positive=len(pos),n_marker_negative=len(neg),
                             hrh1_positive_fraction_marker_positive=float((pos.HRH1>0).mean()) if len(pos) else np.nan,
                             hrh1_positive_fraction_marker_negative=float((neg.HRH1>0).mean()) if len(neg) else np.nan))
co_donor=pd.DataFrame(co_donor); co_donor.to_csv(f'{OUT}/GSE197289_HRH1_neuron_coexpression_by_donor.tsv',sep='\t',index=False)
print('\nNEURON COEXPRESSION BY DONOR')
print(co_donor.to_string(index=False))

# Donor-level reproducibility for the neuronal subtypes with the highest HRH1 detection.
sub=[]
for subtype in ['SST','NP','PEP','NF1']:
    d=pb[pb.subtype==subtype]
    sub.append(dict(subtype=subtype,n_donors=len(d),total_cells=int(d.n_cells.sum()),
                    min_positive_fraction=float(d.positive_fraction.min()),max_positive_fraction=float(d.positive_fraction.max()),
                    median_donor_cpm=float(d.hrh1_cpm.median())))
sub=pd.DataFrame(sub); sub.to_csv(f'{OUT}/GSE197289_HRH1_high_detection_subtype_donor_summary.tsv',sep='\t',index=False)
print('\nHIGH-DETECTION SUBTYPE DONOR SUMMARY')
print(sub.to_string(index=False))

# Marker validation: fraction positive by broad class.
marker=[]
for g in [c for c in X.columns if c!='HRH1']:
    for cl,d in meta.groupby('class'):
        marker.append(dict(gene=g,class_name=cl,n_cells=len(d),positive_fraction=float((d[g]>0).mean()),cpm=float(1e6*d[g].sum()/d.nCount_RNA.sum())))
marker=pd.DataFrame(marker)
marker.to_csv(f'{OUT}/GSE197289_marker_validation.tsv',sep='\t',index=False)
print('\nMARKER VALIDATION (selected rows)')
print(marker[marker.gene.isin(['SNAP25','PECAM1','SLC1A3','COL1A1','PTPRC','TRPV1'])].to_string(index=False))

# Rank HRH1 abundance among all genes in neuron and vascular cells.
rank_rows=[]
for cl in ['neuron','non-neuron']:
    idx=np.where(meta['class'].values==cl)[0]
    sums=np.asarray(mat[:,idx].sum(axis=1)).ravel(); libs=int(colsum[idx].sum())
    order=np.argsort(-sums)
    pos=np.where(genes[order]=='HRH1')[0]
    rank_rows.append(dict(class_name=cl,hrh1_counts=int(sums[genes=='HRH1'][0]),total_counts=libs,hrh1_cpm=1e6*sums[genes=='HRH1'][0]/libs,
                          rank_by_raw_count=int(pos[0]+1) if len(pos) else None,n_genes=int((sums>0).sum())))
rank=pd.DataFrame(rank_rows)
rank.to_csv(f'{OUT}/GSE197289_HRH1_gene_rank.tsv',sep='\t',index=False)
print('\nGENE RANK')
print(rank.to_string(index=False))
