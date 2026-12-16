import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,spearmanr
root='/app/analysis/downloads/'
mods=pd.read_csv(root+'model_list_latest.csv.gz',low_memory=False)
mods=mods[mods.tissue.str.lower().eq('breast')].copy()
# expression median across available assays/sources
x=pd.read_csv(root+'cmpp_rnaseq_genes.csv')
e=x.groupby(['model_id','symbol']).agg(tpm=('tpm','median'),read_count=('read_count','sum'),n=('tpm','size')).reset_index()
t=e.pivot(index='model_id',columns='symbol',values='tpm').reset_index()
# DepMap 25Q2 subset PRMT5 column only
s=pd.read_csv(root+'zenodo_scores.csv',usecols=['Unnamed: 0','PRMT5 (10419)'])
s=s.rename(columns={'Unnamed: 0':'BROAD_ID','PRMT5 (10419)':'depmap_prmt5'})
d=mods[['model_id','model_name','BROAD_ID','CCLE_ID','cancer_type_detail']].merge(t,on='model_id',how='left').merge(s,on='BROAD_ID',how='left')
# RB genotype: homozygous deletion or high-burden truncating/splice mutation with <=1 copy
mut=pd.read_csv(root+'mutations_summary_20260724.csv',low_memory=False)
lof_effects={'nonsense','frameshift','essential_splice','ess_splice','splice','splice_region','loss_of_function','start_lost','stop_gained'}
# Inspect all non-synonymous effect labels to avoid invented labels by print
rb=mut[(mut.gene_symbol=='RB1') & mut.model_id.isin(mods.model_id)].copy()
trunc=rb[rb['effect'].astype(str).str.contains('nonsense|frameshift|splice|loss|stop|start',case=False,regex=True,na=False)]
# CN across all sources; minimum gives deletion evidence, duplicates across assay sources retained
cn=pd.read_csv(root+'cnv_summary_20260804.csv',usecols=['model_name','model_id','symbol','total_copy_number','cn_category','source','data_type'],low_memory=False)
rc=cn[(cn.symbol=='RB1')&cn.model_id.isin(mods.model_id)].groupby('model_id').total_copy_number.min()
# one high-VAF truncating variant is biallelic when total CN <=1 (or source-exclusive unresolved)
tr=trunc.groupby('model_id').vaf.max()
d=d.join(rc.rename('rb1_min_cn'),on='model_id').join(tr.rename('rb1_lof_max_vaf'),on='model_id')
d['rb_loss']=((d.rb1_min_cn==0) | ((d.rb1_lof_max_vaf>=0.6)&(d.rb1_min_cn<=1))).fillna(False)
# ER operational cutoff 5 TPM, sensitivity cutoffs later
d['ER']=pd.NA; d.loc[d.ESR1.notna(),'ER']=(d.loc[d.ESR1.notna(),'ESR1']>=5).astype(bool)
d['scored']=d.depmap_prmt5.notna()
print('Breast models',len(d),'with expression',d.ESR1.notna().sum(),'with DepMap PRMT5 score',d.scored.sum())
print('\nExpression availability')
print(d[d.scored][['model_name','ESR1','PGR','ERBB2','RB1','depmap_prmt5','rb1_min_cn','rb1_lof_max_vaf','ER','rb_loss']].sort_values(['rb_loss','ER','ESR1'],ascending=[False,False,False]).to_string(index=False,float_format=lambda y:f'{y:.3f}'))
q=d[d.scored & d.ESR1.notna()].copy()
print('\nFour-cell summary (operational ER>=5 TPM; bi-allelic RB loss)')
g=q.groupby(['ER','rb_loss']).agg(n=('model_name','size'),mean=('depmap_prmt5','mean'),median=('depmap_prmt5','median'),min=('depmap_prmt5','min'),max=('depmap_prmt5','max')).reset_index()
print(g.to_string(index=False))
# Effect association within breast lines with measured ESR1
print('\nSpearman ESR1 TPM vs PRMT5 effect all breast',spearmanr(q.ESR1,q.depmap_prmt5,nan_policy='omit'))
print('Spearman ESR1 vs PRMT5 effect ER-negative (<5)',spearmanr(q.loc[q.ER==False,'ESR1'],q.loc[q.ER==False,'depmap_prmt5'],nan_policy='omit'))
for th in [0.5,1,2,5,10]:
 q['er']=q.ESR1>=th
 names=['nonER','ER']
 a=q.loc[q.er,'depmap_prmt5'];b=q.loc[~q.er,'depmap_prmt5']
 print('ER cutoff',th,'n ER/non',len(a),len(b),'median ER/non',round(a.median(),3),round(b.median(),3),'MW p',round(mannwhitneyu(a,b).pvalue,4))
# Compare PRMT5 to all scored genes for selectivity: compute per-model percentile/rank and distribution across lineage from score matrix? loaded only PRMT5 here; done separately.
# PGR agreement with ESR1 threshold
print('\nESR1 threshold sensitivity count of ER+ among scored')
print({th:int((q.ESR1>=th).sum()) for th in [0.5,1,2,5,10]})
print('PGR>=0.1 agreement ESR1>=5:',pd.crosstab(q.ER,q.PGR>=0.1).to_dict())
for name in ['depmap_prmt5','sanger_prmt5']:
 pass
# Save analytical table
q.to_csv('/app/analysis/breast_dependency_table.csv',index=False)
