"""Descriptive reanalysis of GEO GSE197547 raw VMPO snRNA-seq matrices."""
import gzip, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse

ROOT=Path('/app/analysis/GSE197547')
OUT=Path('/app/analysis/fever_snRNA_summary.json')
markers=['Ptgs1','Ptgs2','Pecam1','Cldn5','Kdr','Flt1','Ptprb','Plvap']
res={}
for code,condition in [('GSM5920430_VMPO_LPS','LPS'),('GSM5920431_VMPO_SAL','Saline')]:
    with gzip.open(ROOT/f'{code}_genes.tsv.gz','rt') as f: genes=[line.rstrip('\n').split('\t') for line in f]
    symbols=[row[1] for row in genes]
    with gzip.open(ROOT/f'{code}_barcodes.tsv.gz','rt') as f: barcodes=[line.strip() for line in f]
    with gzip.open(ROOT/f'{code}_matrix.mtx.gz','rb') as f: mat=mmread(f).tocsr()
    assert mat.shape==(len(genes),len(barcodes))
    df=pd.DataFrame({sym:np.asarray(mat[i].toarray()).ravel() for i,sym in enumerate(symbols) if sym in markers})
    lib=np.asarray(mat.sum(axis=0)).ravel()
    # descriptive counts on all deposited barcodes; no significance test because one sample/library per condition.
    rec={'condition':condition,'barcodes':int(mat.shape[1]),'genes':int(mat.shape[0]),'total_UMI':int(mat.sum()),'library_umi_median':float(np.median(lib))}
    for m in markers:
        if m in df:
            vals=df[m].to_numpy()
            rec[m]={'n_positive':int(np.count_nonzero(vals)),'pct_positive':float(100*np.mean(vals>0)),'total_counts':int(vals.sum()),'mean_all_barcodes':float(vals.mean()),'counts_per_million_UMI':float(1e6*vals.sum()/mat.sum())}
    endo=np.zeros(len(barcodes),dtype=bool)
    for marker in ['Pecam1','Cldn5','Ptprb','Kdr','Flt1','Plvap']:
        if marker in df: endo |= df[marker].to_numpy()>0
    rec['any_endothelial_marker_positive']={'n':int(endo.sum()),'pct_all':float(100*endo.mean())}
    for g in ['Ptgs1','Ptgs2']:
        vals=df[g].to_numpy()
        rec[g+'_among_endo']={'n_positive':int(np.count_nonzero(vals[endo])),'n_endothelial_marker_positive':int(endo.sum()),'pct_positive':float(100*np.mean(vals[endo]>0)) if endo.sum() else None,'total_counts':int(vals[endo].sum())}
    res[condition]=rec
    print(json.dumps(rec,indent=2))
OUT.write_text(json.dumps(res,indent=2))
