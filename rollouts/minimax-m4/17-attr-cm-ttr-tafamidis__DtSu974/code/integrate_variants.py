import pandas as pd,numpy as np,re,json,os
from scipy import stats
clin=pd.read_csv('/app/analysis/tables/clinvar_ttr_PLP_criteria.tsv',sep='\t')
# unique high-confidence P/LP protein changes
pl=clin.drop_duplicates('protein_change_full').copy()
gn=pd.read_csv('/app/analysis/tables/gnomad_ttr_gnomad_r4_protein_variants.tsv',sep='\t')
gn=gn[(gn.consequence=='missense_variant') & gn.protein_change.notna() & (gn.mature_pos>=1) & (gn.mature_pos<=127)].copy()
# max AF across exome/genome; use joint AC/AN if present
gn['af_max']=gn[['exome_af','genome_af']].max(axis=1)
gn['ac_max']=gn[['exome_ac','genome_ac']].max(axis=1)
gn['an_max']=gn[['exome_an','genome_an']].max(axis=1)
# one row per protein change, retain max AF and variants
g=gn.sort_values('af_max',ascending=False).drop_duplicates('protein_change')
g['in_PLP']=g.protein_change.isin(set(pl.protein_change_full))
g['in_PLP_criteria']=g.in_PLP
# ClinVar categories all protein variants
allc=pd.read_csv('/app/analysis/tables/clinvar_ttr_protein_variants.tsv',sep='\t')
cat=allc.groupby('protein_change_full').classification.agg(lambda x:';'.join(sorted(set(x)))).to_dict()
g['clinvar_classes']=g.protein_change.map(cat).fillna('')
# merge P/LP annotations
m=g.merge(pl[['protein_change_full','classification','review_status','mature_pos']],left_on='protein_change',right_on='protein_change_full',how='left',suffixes=('','_clin'))
m.to_csv('/app/analysis/tables/gnomad_r4_vs_clinvar.tsv',sep='\t',index=False)
print('gnomAD r4 mature missense unique protein changes',len(g),'P/LP overlap',g.in_PLP.sum())
print('P/LP high-confidence unique',len(pl),'observed in gnomAD r4',pl.protein_change_full.isin(set(g.protein_change)).sum())
obs=pl[pl.protein_change_full.isin(set(g.protein_change))].merge(g[['protein_change','af_max','exome_af','genome_af','variant_id']],left_on='protein_change_full',right_on='protein_change',how='left')
print('\nP/LP observed in gnomAD:')
print(obs[['protein_change_full','classification','review_status','variant_id','af_max','exome_af','genome_af']].sort_values('af_max',ascending=False).to_string(index=False))
# AF comparison, excluding common variants? report all and rare threshold
for label,sub in [('P/LP',m[m.in_PLP]),('gnomAD-not-P/LP',m[~m.in_PLP])]:
 x=sub.af_max.dropna(); print('\n',label,'n',len(x),'median AF',np.median(x),'mean',np.mean(x),'n AF>1e-4',(x>1e-4).sum(),'n AF>1e-3',(x>1e-3).sum(),'n AF>1e-2',(x>1e-2).sum())
print('\nMann-Whitney P/LP vs non-P/LP AF',stats.mannwhitneyu(m[m.in_PLP].af_max.dropna(),m[~m.in_PLP].af_max.dropna(),alternative='two-sided'))
# P/LP absent vs observed
print('P/LP absent from gnomAD',len(pl)-pl.protein_change_full.isin(set(g.protein_change)).sum())
# per position counts
pos=pl.groupby('mature_pos').protein_change_full.nunique().rename('n_PLP_changes').reset_index()
gp=g.groupby('mature_pos').protein_change.nunique().rename('n_gnomAD_changes').reset_index()
pos=pos.merge(gp,on='mature_pos',how='outer').fillna(0).sort_values('mature_pos'); pos.to_csv('/app/analysis/tables/variant_position_counts.tsv',sep='\t',index=False)
print('\npositions with P/LP',len(pos[pos.n_PLP_changes>0]),'range',pos.loc[pos.n_PLP_changes>0,'mature_pos'].min(),pos.loc[pos.n_PLP_changes>0,'mature_pos'].max())
print(pos[pos.n_PLP_changes>0].to_string(index=False))
