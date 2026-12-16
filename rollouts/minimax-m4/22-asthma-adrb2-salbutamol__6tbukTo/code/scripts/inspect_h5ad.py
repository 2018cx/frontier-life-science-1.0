#!/usr/bin/env python3
import sys, json
import anndata as ad
p=sys.argv[1]
a=ad.read_h5ad(p,backed='r')
print(a)
print('obs columns',a.obs.columns.tolist())
print('var columns',a.var.columns.tolist())
for c in a.obs.columns:
    s=a.obs[c]
    print('\nOBS',c,'dtype',s.dtype,'nunique',s.nunique(dropna=False))
    print(s.value_counts(dropna=False).head(30).to_string())
print('\nvar names matching')
print(a.var_names[a.var_names.isin(['ADRB1','ADRB2','ADRB3','ACTA2','TAGLN','MYH11','CNN1','DES','ACTG2','ASCL3','SCARA5'])].tolist())
print('layers',list(a.layers.keys()),'raw',a.raw is not None,'X',a.X)
print('uns keys',list(a.uns.keys())[:100])
