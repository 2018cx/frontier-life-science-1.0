import pandas as pd,numpy as np
from scipy import stats
m=pd.read_csv('/app/analysis/tables/struct_residue_metrics_3TCT.tsv',sep='\t')
# aggregate across chains: min distance, mean relative SASA, min interface distance
pos=m.groupby('pos').agg(rel_sasa=('rel_sasa','mean'),sasa=('sasa','mean'),dist_ligand=('dist_ligand','min'),dist_other_chain=('dist_other_chain','min'),n_chains=('chain','size')).reset_index()
pos.to_csv('/app/analysis/tables/struct_position_metrics_3TCT.tsv',sep='\t',index=False)
pl=pd.read_csv('/app/analysis/tables/clinvar_ttr_PLP_criteria.tsv',sep='\t').drop_duplicates('protein_change_full')
gn=pd.read_csv('/app/analysis/tables/gnomad_ttr_gnomad_r4_protein_variants.tsv',sep='\t')
gn=gn[(gn.consequence=='missense_variant')&gn.protein_change.notna()&(gn.mature_pos>=1)&(gn.mature_pos<=127)].copy(); gn['af_max']=gn[['exome_af','genome_af']].max(axis=1); gn=gn.sort_values('af_max',ascending=False).drop_duplicates('protein_change')
gn['group']=np.where(gn.protein_change.isin(set(pl.protein_change_full)),'P/LP','gnomAD-only')
gn=gn.merge(pos,left_on='mature_pos',right_on='pos',how='left')
pl2=pl.merge(pos,left_on='mature_pos',right_on='pos',how='left')
print('P/LP positions with structure',pl2.rel_sasa.notna().sum(),'of',len(pl2))
print('gnomAD positions with structure',gn.rel_sasa.notna().sum(),'of',len(gn))
for col in ['rel_sasa','dist_ligand','dist_other_chain']:
 a=pl2[col].dropna(); b=gn[gn.group=='gnomAD-only'][col].dropna()
 print('\n',col,'P/LP n',len(a),'median',np.median(a),'mean',np.mean(a),'gnomAD-only n',len(b),'median',np.median(b),'mean',np.mean(b),'MW p',stats.mannwhitneyu(a,b,alternative='two-sided').pvalue)
# classify structural categories
for df,name in [(pl2,'P/LP'),(gn,'gnomAD')]:
 df['buried']=df.rel_sasa<0.2
 df['near_ligand']=df.dist_ligand<5
 df['interface']=df.dist_other_chain<5
 print('\n',name)
 for c in ['buried','near_ligand','interface']:
  print(c,df[c].sum(),'/',len(df),df[c].mean())
# position-level enrichment, avoiding multiple variants per position
ppos=pl2.groupby('pos').agg(n_PLP=('protein_change_full','nunique'),rel_sasa=('rel_sasa','first'),dist_ligand=('dist_ligand','first'),dist_other_chain=('dist_other_chain','first')).reset_index()
gpos=gn[gn.group=='gnomAD-only'].groupby('mature_pos').agg(n_gnomAD=('protein_change','nunique'),rel_sasa=('rel_sasa','first'),dist_ligand=('dist_ligand','first'),dist_other_chain=('dist_other_chain','first')).reset_index().rename(columns={'mature_pos':'pos'})
print('\nP/LP position-level',len(ppos),'gnomAD-only positions',len(gpos))
for col in ['rel_sasa','dist_ligand','dist_other_chain']:
 a=ppos[col].dropna(); b=gpos[col].dropna(); print(col,'P/LP pos median',np.median(a),'gnomAD pos median',np.median(b),'MW',stats.mannwhitneyu(a,b).pvalue)
# save
pl2.to_csv('/app/analysis/tables/PLP_structural_metrics.tsv',sep='\t',index=False); gn.to_csv('/app/analysis/tables/gnomAD_structural_metrics.tsv',sep='\t',index=False)
