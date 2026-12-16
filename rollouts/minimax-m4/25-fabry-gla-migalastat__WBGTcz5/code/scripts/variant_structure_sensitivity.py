#!/usr/bin/env python3
"""Sensitivity analyses for GLA pathogenic-position structural enrichment."""
import re,pandas as pd
from scipy import stats
OUT='/app/analysis/results'
cv=pd.read_csv(f'{OUT}/clinvar_gla_classified.tsv',sep='\t')
gn=pd.read_csv(f'{OUT}/gnomad_gla_missense_positions.tsv',sep='\t')
st=pd.read_csv(f'{OUT}/gla_3S5Y_chainA_residue_features.tsv',sep='\t')
gset=set(gn.position)
def positions(df):
 out=set()
 for e in df.p_expr.dropna():
  out.update(int(z) for aa,z in re.findall(r'([A-Z][a-z]{2})(\d+)',e) if aa!='Ter')
 return out
rows=[]
for label,df,exclude_overlap in [
 ('all_PLP_missense',cv[cv.is_mane_small&cv.is_PLP&cv.criteria_provided&(cv.variant_class=='missense')],False),
 ('all_PLP_missense',cv[cv.is_mane_small&cv.is_PLP&cv.criteria_provided&(cv.variant_class=='missense')],True),
 ('multi_submitter_PLP_missense',cv[cv.is_mane_small&cv.is_PLP&cv.review_status.eq('criteria provided, multiple submitters, no conflicts')&(cv.variant_class=='missense')],False)]:
 pset=positions(df); control=gset-pset if exclude_overlap else gset
 A=st[st.position.isin(pset)];B=st[st.position.isin(control)]
 for f in ['buried_relSASA_lt_0p2','pocket_contact_4A','near_pocket_8A']:
  table=[[int(A[f].sum()),int((~A[f]).sum())],[int(B[f].sum()),int((~B[f]).sum())]]
  odds,p=stats.fisher_exact(table)
  rows.append(dict(analysis=label,exclude_overlap=exclude_overlap,feature=f,odds_ratio=odds,p_value=p,table=str(table),n_case=len(A),n_control=len(B)))
 u,p=stats.mannwhitneyu(A.min_distance_to_DGJ_A,B.min_distance_to_DGJ_A)
 rows.append(dict(analysis=label,exclude_overlap=exclude_overlap,feature='distance_to_DGJ',odds_ratio=None,p_value=p,table=f'median {A.min_distance_to_DGJ_A.median():.3f} vs {B.min_distance_to_DGJ_A.median():.3f}',n_case=len(A),n_control=len(B)))
out=pd.DataFrame(rows);out.to_csv(f'{OUT}/variant_structure_sensitivity.tsv',sep='\t',index=False)
print(out.to_string(index=False))
