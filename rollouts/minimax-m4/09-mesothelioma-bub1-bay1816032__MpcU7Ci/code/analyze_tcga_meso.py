import json,glob,os,re
import pandas as pd,numpy as np
from scipy import stats
j=json.load(open('/app/analysis/gdc_files.json')); hits=j['data']['hits']
# expression
expr=[]
for h in hits:
 if h['data_type']!='Gene Expression Quantification': continue
 case=h['cases'][0]['submitter_id']; p=f"/app/analysis/gdc_meso/expr/{h['id']}.tsv"
 d=pd.read_csv(p,sep='\t',comment='#')
 for gene in ['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','CDC20','CCNB1','CCNA2','CDKN1A','MKI67','PCNA','AURKA','PLK1','NDC80','TTK']:
  x=d[d.gene_name==gene]
  if len(x):
   r=x.iloc[0]; expr.append(dict(case=case,gene=gene,tpm=float(r.tpm_unstranded),counts=float(r.unstranded),fpkm=float(r.fpkm_unstranded)))
expr=pd.DataFrame(expr); expr['log2_tpm1']=np.log2(expr.tpm+1)
expr.to_csv('/app/analysis/tcga_meso_expression.csv',index=False)
wide=expr.pivot(index='case',columns='gene',values='log2_tpm1')
print('expr cases',wide.shape); print(wide[['BUB1','BUB1B','BUB3','MAD2L1','CDC20','CCNB1','CDKN1A']].describe().round(3).to_string())
# segment metrics per file
seg=[]
for h in hits:
 if h['data_type']!='Masked Copy Number Segment': continue
 case=h['cases'][0]['submitter_id']; p=f"/app/analysis/gdc_meso/seg/{h['id']}.tsv"
 d=pd.read_csv(p,sep='\t')
 d=d[d.Chromosome.astype(str).isin([str(i) for i in range(1,23)])].copy()
 d['length']=d.End-d.Start+1
 d['absmean']=d.Segment_Mean.abs()
 total=d.length.sum()
 seg.append(dict(case=case,file_id=h['id'],n_segments=len(d),total_bp=total,
  weighted_mean=float((d.Segment_Mean*d.length).sum()/total),
  weighted_abs=float((d.absmean*d.length).sum()/total),
  frac_abs_ge_0_2=float(d.loc[d.absmean>=0.2,'length'].sum()/total),
  frac_abs_ge_0_3=float(d.loc[d.absmean>=0.3,'length'].sum()/total),
  frac_abs_ge_0_5=float(d.loc[d.absmean>=0.5,'length'].sum()/total),
  n_abs_ge_0_2=int((d.absmean>=0.2).sum()),n_abs_ge_0_3=int((d.absmean>=0.3).sum()),
  max_abs=float(d.absmean.max()),median_abs=float(d.absmean.median())))
seg=pd.DataFrame(seg); seg.to_csv('/app/analysis/tcga_meso_segment_metrics_file.csv',index=False)
# aggregate technical replicates by case (mean metrics)
agg=seg.groupby('case').agg({'n_segments':'mean','weighted_mean':'mean','weighted_abs':'mean','frac_abs_ge_0_2':'mean','frac_abs_ge_0_3':'mean','frac_abs_ge_0_5':'mean','n_abs_ge_0_2':'mean','n_abs_ge_0_3':'mean','max_abs':'mean','median_abs':'mean'}).reset_index()
agg.to_csv('/app/analysis/tcga_meso_segment_metrics_case.csv',index=False)
print('segment files',seg.shape,'cases',agg.shape); print(agg.describe().round(4).to_string())
# merge and correlations
m=wide.reset_index().merge(agg,on='case',how='inner'); print('merged',m.shape)
for metric in ['weighted_abs','frac_abs_ge_0_2','frac_abs_ge_0_3','frac_abs_ge_0_5','n_abs_ge_0_2','n_segments','max_abs']:
 for gene in ['BUB1','BUB1B','BUB3','MAD2L1','CDC20','CCNB1','CDKN1A']:
  x=m[gene]; y=m[metric]
  ok=x.notna()&y.notna(); pr=stats.pearsonr(x[ok],y[ok]); sr=stats.spearmanr(x[ok],y[ok])
  print(metric,gene,'n',ok.sum(),'pearson r %.3f p %.3g'%(pr[0],pr[1]),'spearman rho %.3f p %.3g'%(sr[0],sr[1]))
m.to_csv('/app/analysis/tcga_meso_bub1_aneuploidy.csv',index=False)
