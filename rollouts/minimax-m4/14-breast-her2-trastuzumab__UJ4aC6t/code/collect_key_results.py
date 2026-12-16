import pandas as pd,numpy as np,json,os
from scipy import stats
base='/app/analysis'
out={}
# TCGA
x=pd.read_csv(base+'/tcga_brca_erbb2_case_level.tsv',sep='\t'); out['tcga']={'n':len(x),'spearman':stats.spearmanr(x.erbb2_seg_mean,x.log2_tpm1)._asdict(),'pearson':stats.pearsonr(x.erbb2_seg_mean,x.log2_tpm1)._asdict()}
for th in [0.5,1.0,1.5,2.0]:
 g=x.erbb2_seg_mean>=th; out['tcga'][f'cn_{th}']={'n_high':int(g.sum()),'frac':float(g.mean()),'median_tpm_high':float(x.loc[g,'tpm'].median()),'median_tpm_low':float(x.loc[~g,'tpm'].median()),'mwu_p':float(stats.mannwhitneyu(x.loc[g,'tpm'],x.loc[~g,'tpm']).pvalue)}
r=pd.read_csv(base+'/tcga_brca_erbb2_rppa_merged.tsv',sep='\t'); out['tcga_rppa']={'n':len(r),'her2_cn_spearman':stats.spearmanr(r.erbb2_seg_mean,r.HER2)._asdict(),'pher2_cn_spearman':stats.spearmanr(r.erbb2_seg_mean,r.HER2_pY1248)._asdict(),'akt_cn_spearman':stats.spearmanr(r.erbb2_seg_mean,r.AKT_pS473)._asdict()}
# DepMap
b=pd.read_csv(base+'/depmap_breast_erbb2_complete.tsv',sep='\t'); out['depmap']={'n':len(b),'cn_effect_spearman':stats.spearmanr(b.cn_log2,b.effect)._asdict(),'expr_effect_spearman':stats.spearmanr(b.expr_log2_tpm,b.effect)._asdict(),'cn_dep_spearman':stats.spearmanr(b.cn_log2,b.dependency)._asdict(),'expr_dep_spearman':stats.spearmanr(b.expr_log2_tpm,b.dependency)._asdict()}
for th in [1.0,1.5,2.0]:
 g=b.cn_log2>=th; out['depmap'][f'cn_{th}']={'n_high':int(g.sum()),'effect_high_median':float(b.loc[g,'effect'].median()),'effect_low_median':float(b.loc[~g,'effect'].median()),'effect_mwu_p':float(stats.mannwhitneyu(b.loc[g,'effect'],b.loc[~g,'effect']).pvalue),'dep_high_median':float(b.loc[g,'dependency'].median()),'dep_low_median':float(b.loc[~g,'dependency'].median()),'dep_mwu_p':float(stats.mannwhitneyu(b.loc[g,'dependency'],b.loc[~g,'dependency']).pvalue)}
# Sanger
s=pd.read_csv(base+'/sanger_breast_erbb2_complete.tsv',sep='\t'); out['sanger']={'n':len(s),'cn_effect_spearman':stats.spearmanr(s.cn_ratio,s.effect)._asdict(),'cn_dep_spearman':stats.spearmanr(s.cn_ratio,s.dependency)._asdict()}
# structure
st=pd.read_csv(base+'/structure_interface_summary.tsv',sep='\t'); out['structures']=st.to_dict('records')
# GSE284388
res=pd.read_csv(base+'/gse284388_deseq2_results.tsv',sep='\t'); out['gse284388']={}
for c,g in res.groupby('contrast'): out['gse284388'][c]={'n':len(g),'padj05':int((g.padj<.05).sum()),'padj1':int((g.padj<.1).sum())}
sc=pd.read_csv(base+'/gse284388_cellcycle_score.tsv',sep='\t'); out['gse284388']['cellcycle']={}
for a,bname in [('herceptin','control'),('biosimilar','control'),('herceptin','biosimilar')]:
 A=sc[sc.group==a].score;B=sc[sc.group==bname].score; out['gse284388']['cellcycle'][a+'_vs_'+bname]={'delta':float(A.mean()-B.mean()),'p':float(stats.ttest_ind(A,B,equal_var=False).pvalue)}
# paired patient
for acc,file in [('gse114082','gse114082_selected_gene_effects.tsv'),('gse76360','gse76360_selected_gene_effects.tsv')]:
 q=pd.read_csv(base+'/'+file,sep='\t'); out[acc]=q[q.gene.isin(['ERBB2','ERBB3','CCNB1','MKI67','PCNA','MAPK1'])].to_dict('records')
json.dump(out,open(base+'/key_results.json','w'),indent=1,default=str)
print(json.dumps(out,indent=1,default=str)[:12000])
