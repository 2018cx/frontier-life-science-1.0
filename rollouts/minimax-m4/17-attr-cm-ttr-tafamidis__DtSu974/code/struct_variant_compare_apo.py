import pandas as pd,numpy as np
from scipy import stats
m=pd.read_csv('/app/analysis/tables/struct_residue_metrics_1F41.tsv',sep='\t');pos=m.groupby('pos').agg(rel_sasa=('rel_sasa','mean'),sasa=('sasa','mean'),dist_other_chain=('dist_other_chain','min'),n_chains=('chain','size')).reset_index();pos.to_csv('/app/analysis/tables/struct_position_metrics_1F41.tsv',sep='\t',index=False)
pl=pd.read_csv('/app/analysis/tables/clinvar_ttr_PLP_criteria.tsv',sep='\t').drop_duplicates('protein_change_full').merge(pos,left_on='mature_pos',right_on='pos',how='left')
g=pd.read_csv('/app/analysis/tables/gnomad_ttr_gnomad_r4_protein_variants.tsv',sep='\t');g=g[(g.consequence=='missense_variant')&g.protein_change.notna()&(g.mature_pos>=1)&(g.mature_pos<=127)].copy();g['af_max']=g[['exome_af','genome_af']].max(axis=1);g=g.sort_values('af_max',ascending=False).drop_duplicates('protein_change');g=g[~g.protein_change.isin(set(pl.protein_change_full))].merge(pos,left_on='mature_pos',right_on='pos',how='left')
for col in ['rel_sasa','dist_other_chain']:
 a=pl[col].dropna();b=g[col].dropna();print(col,'P/LP',len(a),np.median(a),'gnomAD-only',len(b),np.median(b),'MW',stats.mannwhitneyu(a,b).pvalue)
print('buried P/LP',(pl.rel_sasa<.2).sum(),pl.rel_sasa.notna().sum(),'gnomAD',(g.rel_sasa<.2).sum(),g.rel_sasa.notna().sum())
pl.to_csv('/app/analysis/tables/PLP_structural_metrics_apo.tsv',sep='\t',index=False);g.to_csv('/app/analysis/tables/gnomAD_structural_metrics_apo.tsv',sep='\t',index=False)
