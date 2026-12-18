from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import ttest_ind, mannwhitneyu
from statsmodels.api import GLM, families
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

# Previously downloaded annotation, from Ensembl's sequence lookup service.
# IDs identify genes; no external expression estimates are used.
targets={
'DUSP6':'ENSG00000139318','DUSP4':'ENSG00000120875','DUSP5':'ENSG00000138166',
'ETV4':'ENSG00000175832','ETV5':'ENSG00000244405','SPRY2':'ENSG00000136158',
'SPRY4':'ENSG00000187678','FOS':'ENSG00000170345',
'MKI67':'ENSG00000148773','BRAF':'ENSG00000157764','MAP2K1':'ENSG00000169032'}
c=pd.read_csv('/app/analysis/gse188469_counts_matrix.csv',index_col=0)
meta=pd.read_csv('/app/analysis/gse188469_sample_metadata.csv')
meta=meta[meta.gsm.isin(c.columns)].copy()
meta['line']=meta.title.str.split(' - ').str[0]
meta['genotype']=np.where(meta.genotype.eq('BRAF V600E-positive'),'V600E','WT')
meta['hour']=meta.title.str.extract(r'\((\d+) h\)').astype(int)
meta['treatment']=np.where(meta.title.str.contains('PLX4032'),'drug','DMSO')
meta=meta.set_index('gsm').loc[c.columns]
print('design\n',meta.groupby(['line','genotype','hour','treatment']).size().to_string())
print('library integer',c.sum().to_string())
# Standard median-of-ratios DESeq2 size factors: geometric means over genes
# with all nonzero counts, followed by median per-sample count ratios.
nz=(c>0).all(axis=1)
geo=np.exp(np.log(c.loc[nz]).mean(axis=1))
logratio=np.log(c.loc[nz].div(geo,axis=0))
lrsf=np.exp(logratio.median())
cpm=c.div(c.sum())*1e6
# General expressed-gene CPM for concise signature summary.
print('genes positive in all samples',nz.sum())
print('size factors\n',lrsf.to_string())
print('counts raw in output genes\n',c.loc[list(targets.values())].to_string())
nb=c.div(lrsf)
logc=np.log2(nb+1)
normcpm=np.log2(cpm+1)
# Store with unambiguous normalized data.
pd.concat([c,nb.add_suffix('_normalized')],axis=1).to_csv('/app/analysis/rnaseq_normalized_counts.csv')

# Within-line, two-versus-two contrasts at each time are exact and permit
# Welch t-tests; genotype interaction is modelled across line and time blocks.
records=[]
for (line_name,hour),m in meta.groupby(['line','hour']):
 control=m[m.treatment.eq('DMSO')].index;drug=m[m.treatment.eq('drug')].index
 assert len(control)==len(drug)==2
 for gene,gene_id in targets.items():
  a=logc.loc[gene_id,drug];b=logc.loc[gene_id,control]
  delta=float(a.mean()-b.mean())
  test=ttest_ind(a,b,equal_var=False)
  records.append(dict(line=line_name,genotype=m.genotype.iloc[0],hour=hour,gene=gene,gene_id=gene_id,log2FC=delta,fold_change=2**delta,p=test.pvalue))
within=pd.DataFrame(records)
print('\nwithin-line target contrasts\n',within.pivot(index=['line','genotype','hour'],columns='gene',values='log2FC').round(4).to_string())
print('\nsignature per line and time')
sig=[targets[x] for x in ['DUSP6','DUSP5','ETV4','ETV5','SPRY2','SPRY4','FOS']]
sigdf=within[within.gene.isin(['DUSP6','DUSP5','ETV4','ETV5','SPRY2','SPRY4','FOS'])].groupby(['line','genotype','hour']).log2FC.agg(['mean','std']).reset_index()
print(sigdf.to_string(index=False))
within.to_csv('/app/analysis/rnaseq_within_line_targets.csv',index=False)
sigdf.to_csv('/app/analysis/rnaseq_signature_per_line.csv',index=False)
print('mutant 24h signature contrast',mannwhitneyu(sigdf[sigdf.genotype.eq('V600E')]['mean'],sigdf[sigdf.genotype.eq('WT') & sigdf.hour.eq(24)]['mean'],alternative='less'))
print('18h WT signature only',sigdf[sigdf.hour.eq(18)].to_string(index=False))
# Count GLM with the same size factors, plus all-target Wald/FDR.
lines=meta.line.astype('category').cat.categories
for hour in [18,24]:
 m=meta[meta.hour.eq(hour)]
 cc=c[m.index]
 # At 18h only WT lines; this provides drug effect in controls, not genotypic selectivity.
 design=pd.get_dummies(m[['line','treatment']].astype('category'),drop_first=True,dtype=float)
 design.insert(0,'intercept',1.)
 print('design',hour,design.to_string())
 if hour==24:
  # Main reports genotype-pooled treatment effect with line fixed effects (4 lines).
  pass
 results=[]
 for gene_id in c.index:
  if c.loc[gene_id].sum()<40:continue
  try:
   fit=GLM(cc.loc[gene_id],design,family=families.NegativeBinomial(alpha=1.0),offset=np.log(lrsf[m.index])).fit(maxiter=100)
   beta=fit.params.get('treatment_drug',np.nan);pval=fit.pvalues.get('treatment_drug',np.nan)
   results.append((gene_id,beta,pval,fit.converged))
  except Exception as error:pass
 out=pd.DataFrame(results,columns=['gene_id','log2FC','p','converged']).set_index('gene_id')
 out['q']=multipletests(out.p,method='fdr_bh')[1]
 out['symbol']=[next((s for s,i in targets.items() if i==g),'') for g in out.index]
 out=out.reindex(columns=['symbol','log2FC','p','q','converged'])
 out=out.sort_values('p')
 out.to_csv(f'/app/analysis/rnaseq_nb_glm_{hour}h.csv')
 print('hours',hour,'tested',len(out),'number q<.05',sum(out.q<.05))
 print(out.head(20).to_string())
 print('targets\n',out.loc[[i for i in targets.values() if i in out.index]].to_string())

# Pre-specified model: within-line drug effect across four lines at 24 h,
# then genotype and drug interaction using line and drug as blocking terms.
# mutate effect coding: intercept with line-specific offsets, drug:V600E term.
m=meta.copy()
cc=c[m.index]
d=pd.get_dummies(m[['line','hour','treatment','genotype']],drop_first=True,dtype=float)
d.insert(0,'intercept',1.)
d['drug_by_V600E']=d['treatment_drug']*d['genotype_V600E']
# Identifiability: genotype_V600E is aliased by line fixed effects, so omit it.
d=d.drop(columns=['genotype_V600E'])
print('interaction design',d.to_string())
irs=[]
for gene_id in targets.values():
 fit=GLM(c.loc[gene_id],d,family=families.NegativeBinomial(alpha=1.),offset=np.log(lrsf)).fit(maxiter=100)
 irs.append((gene_id,next(s for s,i in targets.items() if i==gene_id),fit.params['drug_by_V600E'],fit.pvalues['drug_by_V600E']))
ir=pd.DataFrame(irs,columns=['gene_id','symbol','interaction_log2FC','interaction_p'])
ir['q']=multipletests(ir.interaction_p,method='fdr_bh')[1]
print('genotype x drug interaction, time confounded\n',ir.to_string(index=False))
ir.to_csv('/app/analysis/rnaseq_target_interactions.csv',index=False)
# Proper 18h control test cannot be confounded with genotype since there are only WT cells.
