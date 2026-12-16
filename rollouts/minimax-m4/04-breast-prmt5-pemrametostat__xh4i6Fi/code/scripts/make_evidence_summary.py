import json, numpy as np, pandas as pd
from scipy import stats
R='/app/analysis/results/'
out={}
# structure
s=json.load(open(R+'structure_summary.json')); out['structure']=s
# depmap
m=pd.read_pickle(R+'depmap_master.pkl'); b=m[m.is_cancer_breast]
y=m.PRMT5_gene_effect.dropna(); yb=b.PRMT5_gene_effect.dropna()
out['depmap']={
 'pan_n':len(y),'pan_mean':y.mean(),'pan_median':y.median(),'pan_frac_lt_m05':(y<-.5).mean(),'pan_frac_lt_m1':(y<-1).mean(),
 'breast_n':len(yb),'breast_mean':yb.mean(),'breast_median':yb.median(),'breast_frac_lt_m05':(yb<-.5).mean(),'breast_frac_lt_m1':(yb<-1).mean(),
 'breast_by_er':b.groupby('ER_label').agg(n=('ModelID','size'),n_crispr=('PRMT5_gene_effect','count'),n_expr=('RB1_expr','count'),n_cn=('SegmentAbsoluteCN','count'),strict_rb=('RB1_strict_genetic','sum'),cn1_rb=('RB1_cn1_or_lof','sum'),low_expr_rb=('RB1_expr_low','sum')).reset_index().to_dict('records'),
 'er_pos_crispr_n':int(b[b.ER_label.eq('ER+')].PRMT5_gene_effect.notna().sum()),
 'er_pos_rb_strict_crispr_n':int(b[b.ER_label.eq('ER+')&b.RB1_strict_genetic].PRMT5_gene_effect.notna().sum()),
 'er_pos_rb_cn1_crispr_n':int(b[b.ER_label.eq('ER+')&b.RB1_cn1_or_lof].PRMT5_gene_effect.notna().sum()),
 'er_pos_rb_lowexpr_crispr_n':int(b[b.ER_label.eq('ER+')&b.RB1_expr_low].PRMT5_gene_effect.notna().sum()),
}
# pan strict genetic
z=m[m.PRMT5_gene_effect.notna()];a=z[z.RB1_strict_genetic].PRMT5_gene_effect;c=z[~z.RB1_strict_genetic].PRMT5_gene_effect
out['depmap']['pan_rb_strict']={'def_n':len(a),'def_mean':a.mean(),'def_median':a.median(),'other_n':len(c),'other_mean':c.mean(),'other_median':c.median(),'mwu_p':stats.mannwhitneyu(a,c).pvalue}
# interaction
g=pd.read_csv(R+'depmap_breast_genomewide_rb_esr1_interaction.csv');p=g[g.gene.eq('PRMT5 (10419)')].iloc[0]
out['depmap']['interaction']={'n':int(p.n),'beta':p.interaction_beta,'p':p.interaction_p,'fdr':p.interaction_fdr,'rank':int((g.interaction_p<p.interaction_p).sum()+1),'genes':len(g)}
e=pd.read_csv(R+'depmap_ERpos_genomewide_rb1expr.csv');p=e[e.gene.eq('PRMT5 (10419)')].iloc[0]
out['depmap']['erpos_rb_expr']={'n':11,'beta':p.rb_beta_ERpos,'p':p.p_ERpos,'fdr':p.fdr_ERpos,'rank':int((e.p_ERpos<p.p_ERpos).sum()+1),'genes':len(e)}
# raw avana
r=pd.read_csv(R+'avana_breast_prmt5_raw_model_summary.csv');q=m.merge(r,on='ModelID')
out['avana_raw']={'sequences':101,'models':len(q),'guides':4,'guide_medians':q[['guide1','guide2','guide3','guide4']].median().to_dict(),'raw_chronos_pearson':stats.pearsonr(q.PRMT5_raw_median,q.PRMT5_gene_effect).statistic,'raw_chronos_pearson_p':stats.pearsonr(q.PRMT5_raw_median,q.PRMT5_gene_effect).pvalue,'raw_chronos_spearman':stats.spearmanr(q.PRMT5_raw_median,q.PRMT5_gene_effect).statistic,'raw_chronos_spearman_p':stats.spearmanr(q.PRMT5_raw_median,q.PRMT5_gene_effect).pvalue}
# prism
ps=pd.read_csv(R+'prism_pemrametostat_replicate_summary.csv');z=m.merge(ps,left_on='ModelID',right_on='depmap_id');v=z[['PRMT5_gene_effect','median_LFC','median_raw_LFC']].dropna()
out['prism']={'models':len(ps),'dose_uM':2.5,'days':5,'profiles':6,'median_LFC':ps.median_LFC.median(),'mean_LFC':ps.median_LFC.mean(),'crispr_n':len(v),'pearson_cb':stats.pearsonr(v.PRMT5_gene_effect,v.median_LFC).statistic,'pearson_cb_p':stats.pearsonr(v.PRMT5_gene_effect,v.median_LFC).pvalue,'pearson_raw':stats.pearsonr(v.PRMT5_gene_effect,v.median_raw_LFC).statistic,'pearson_raw_p':stats.pearsonr(v.PRMT5_gene_effect,v.median_raw_LFC).pvalue}
for name in ['median_LFC','median_raw_LFC']:
 g=pd.read_csv(R+f'prism_genomewide_correlation_{name}.csv');p=g[g.gene.eq('PRMT5 (10419)')].iloc[0];out['prism'][name+'_genomewide']={'r':p.r,'p':p.p,'fdr':p.fdr,'rank_p':int((g.p<p.p).sum()+1),'genes':len(g)}
# geo
rb=pd.read_csv(R+'geo_rbko_wt_counts_summary.csv');out['geo_rbko']={}
for cell in ['MCF-7','T47D']:
 a=rb[(rb.cell==cell)&(rb.genotype=='WT')].RB1_log2cpm1;b2=rb[(rb.cell==cell)&(rb.genotype=='RBKO')].RB1_log2cpm1
 out['geo_rbko'][cell]={'log2FC':b2.mean()-a.mean(),'welch_p':stats.ttest_ind(b2,a,equal_var=False).pvalue}
out['geo_rbko']['prmt5_annotated_count_total']=int(rb.PRMT5_annotated_count.sum())
# splicing
ir=pd.read_csv(R+'geo_pem_intron_retention_significant.csv');out['geo_splicing']={'significant_ir_events':len(ir),'positive':int((ir.log2FoldChange>0).sum()),'negative':int((ir.log2FoldChange<0).sum()),'median_log2FC':ir.log2FoldChange.median(),'genes':ir.iloc[:,0].astype(str).str.split('/').str[0].nunique()}
json.dump(out,open(R+'evidence_summary.json','w'),indent=2,default=lambda o:o.item() if hasattr(o,'item') else str(o))
print(json.dumps({k:(v if k!='structure' else {'resolution':v['resolution_A'],'ligand_match':v['ligand_identity']['inchikey_match']}) for k,v in out.items()},indent=2,default=lambda o:o.item() if hasattr(o,'item') else str(o)))
