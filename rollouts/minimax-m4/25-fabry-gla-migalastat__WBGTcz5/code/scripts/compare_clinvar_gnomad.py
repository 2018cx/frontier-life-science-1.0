#!/usr/bin/env python3
import pandas as pd, numpy as np, re
OUT='/app/analysis/results'
cv=pd.read_csv(f'{OUT}/clinvar_gla_classified.tsv',sep='\t')
gn=pd.read_csv(f'{OUT}/gnomad_gla_mane_variants.tsv',sep='\t')
cv=cv[cv.is_mane_small].copy()
# Normalize cDNA strings to exact HGVS coding notation.
def norm(x):
    if pd.isna(x): return None
    x=str(x).strip()
    return x if x.startswith('c.') else 'c.'+x
cv['hgvsc_norm']=cv.cdna_change.map(norm)
gn['hgvsc_norm']=gn.hgvsc.map(norm)
m=cv.merge(gn,on='hgvsc_norm',how='inner',suffixes=('_clinvar','_gnomad'))
m.to_csv(f'{OUT}/clinvar_gnomad_exact_hgvsc_overlap.tsv',sep='\t',index=False)
print('exact HGVS cDNA overlaps',len(m),'unique ClinVar',m.accession.nunique(),'unique gnomAD',m.variant_id.nunique())
for label,mask in [('P/LP',m.is_PLP),('B/LB',m.is_BLB),('VUS/conflicting',~m.is_PLP&~m.is_BLB)]:
 x=m[mask]
 print('\n',label,'records',len(x),'unique',x.accession.nunique())
 if len(x):
  print('classes',x.variant_class.value_counts().to_string())
  print('max exome AF',x.exome_af.max(),'median exome AF',x.exome_af.median(),'hemizygotes',x.exome_hemi.fillna(0).sum())
  print(x[['accession','title','variant_class','germline_classification','variant_id','consequence','exome_ac','exome_an','exome_af','exome_filters','exome_hemi']].sort_values('exome_af',ascending=False).head(30).to_string(index=False))
# pLoF overlap specifically
plof={'frameshift_variant','stop_gained','splice_acceptor_variant','splice_donor_variant'}
x=m[m.is_PLP & m.consequence.isin(plof)]
print('\nP/LP pLoF exact overlaps',len(x))
print(x[['accession','title','variant_id','consequence','exome_ac','exome_af','exome_filters','exome_hemi']].to_string(index=False))
