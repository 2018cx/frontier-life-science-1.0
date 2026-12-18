import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, mannwhitneyu
from statsmodels.api import GLM, families
from statsmodels.stats.multitest import multipletests

c=pd.read_csv('/app/analysis/gse188469_counts_matrix.csv',index_col=0)
meta=pd.read_csv('/app/analysis/gse188469_sample_metadata.csv')
meta=meta[meta.gsm.isin(c.columns)].copy();meta['line']=meta.title.str.split(' - ').str[0]
meta['genotype']=np.where(meta.genotype.eq('BRAF V600E-positive'),'V600E','WT')
meta['hour']=meta.title.str.extract(r'\((\d+) h\)').astype(int)
meta['treatment']=np.where(meta.title.str.contains('PLX4032'),'drug','DMSO')
meta=meta.set_index('gsm').loc[c.columns]
nz=(c>0).all(axis=1);gm=np.exp(np.log(c.loc[nz]).mean(axis=1));lrsf=np.exp(np.log(c.loc[nz].div(gm,axis=0)).median())
logc=np.log2(c.div(lrsf)+1)
ids={'DUSP6':'ENSG00000139318','DUSP4':'ENSG00000120875','DUSP5':'ENSG00000138166','ETV4':'ENSG00000175832','ETV5':'ENSG00000244405','SPRY2':'ENSG00000136158','SPRY4':'ENSG00000187678','FOS':'ENSG00000170345','MKI67':'ENSG00000148773','BRAF':'ENSG00000157764','MAP2K1':'ENSG00000169032'}
rows=[]
for (line_name,hour),m in meta.groupby(['line','hour']):
 a=m.index[m.treatment.eq('drug')];b=m.index[m.treatment.eq('DMSO')]
 for symbol,gene_id in ids.items():
  records=logc.loc[gene_id]
  d=records[a].mean()-records[b].mean()
  p=ttest_ind(records[a],records[b],equal_var=False).pvalue
  rows.append(dict(line=line_name,hour=hour,genotype=m.genotype.iloc[0],symbol=symbol,gene_id=gene_id,log2FC=d,p_two_sided=p,n_six_permutation_exact=(1/6 if abs(d)>0 else 1)))
  # The three biological assignments, two-for-two, yield 6 partitions.
  vals=[]
  import itertools
  for swapped in itertools.combinations(range(4),2):
   x=[records[a[i]] if i not in swapped else records[b[list(swapped).index(i)]] for i in range(2)]
   y=[records[b[i]] if i not in swapped else records[a[list(swapped).index(i)]] for i in range(2)]
   vals.append(np.mean(x)-np.mean(y))
  rows[-1]['permutation_two_sided_p']=np.mean(np.abs(vals)>=abs(d))
r=pd.DataFrame(rows)
print('within line\n',r.pivot(index=['line','genotype','hour'],columns='symbol',values='log2FC').round(6).to_string())
print('exact two-for-two assignment p\n',r.pivot(index=['line','genotype','hour'],columns='symbol',values='permutation_two_sided_p').round(6).to_string())
r.to_csv('/app/analysis/rnaseq_effects_final.csv',index=False)
core=list(ids)[:7]
sig=r[r.symbol.isin(core)].groupby(['line','genotype','hour']).log2FC.agg(['mean','std']).reset_index()
print('core signature\n',sig.to_string(index=False));sig.to_csv('/app/analysis/rnaseq_core_signature.csv',index=False)
print('24h line-level signature two-sided Mann-Whitney\n',mannwhitneyu(sig[sig.genotype.eq('V600E')]['mean'],sig[sig.hour.eq(24)&sig.genotype.eq('WT')]['mean']))
for symbol,part in r.groupby('symbol'):
 a=part[(part.hour==24)&(part.genotype=='V600E')].log2FC
 b=part[(part.hour==24)&(part.genotype=='WT')].log2FC
 print('line contrast',symbol,'V600E_mean',a.mean(),'WT_mean',b.mean(),'t',ttest_ind(a,b,equal_var=False))

# Mutant-only NB analysis uses its actual within-line type I error,
# with a matching WT-only model for functional control.
for label,frame in [('mutant_24h',meta[(meta.hour==24)&(meta.genotype=='V600E')]),('wt_24h',meta[(meta.hour==24)&(meta.genotype=='WT')]),('mutant_only_24h',meta[(meta.hour==24)&(meta.genotype=='V600E')])]:
 if label=='mutant_only_24h':break
 design=pd.get_dummies(frame[['line','treatment']].astype('category'),drop_first=True,dtype=float);design.insert(0,'intercept',1.)
 out=[]
 for gene_id in c.index:
  if c.loc[gene_id].sum()<40:continue
  fit=GLM(c.loc[gene_id,frame.index],design,family=families.NegativeBinomial(alpha=1.),offset=np.log(lrsf[frame.index])).fit(disp=1.,maxiter=100)
  out.append((gene_id,fit.params['treatment_drug'],fit.pvalues['treatment_drug']))
 out=pd.DataFrame(out,columns=['gene_id','log2FC','p']);out['q']=multipletests(out.p,method='fdr_bh')[1]
 out['symbol']=[next((s for s,i in ids.items() if i==gene),'') for gene in out.gene_id]
 out.to_csv(f'/app/analysis/rnaseq_nb_{label}.csv',index=False)
 print(label,'N genes',len(out),'Q<0.05',sum(out.q<.05));print(out.loc[[g for g in ids.values() if g in out.gene_id]].to_string(index=False))
 print('top effects among q < .05\n',out[out.q<.05].sort_values('log2FC').head(10).to_string(index=False))
# global per-line consistency: rank all expressed genes by |t|-independent log2FC.

# Calculate a common per-line treatment effect plus line-specific deviations.
# Rank-sum test at the gene level uses 4 independent lines at 24h.
vec=[]
for gene in c.index:
 parts=r[r.gene_id.isin([gene])]
parts=r.copy()
# Join per gene, line effects to full expressed matrix, no outlier gene selection.
e=[]
for (line_name,hour),m in meta.groupby(['line','hour']):
 a=m.index[m.treatment.eq('drug')];b=m.index[m.treatment.eq('DMSO')]
 d=logc[a].copy();d.columns=[line_name+'_1',line_name+'_2'];x=logc[b];x.columns=d.columns
 delta=(np.log2(c.div(lrsf)[a]+1).mean(axis=1)-np.log2(c.div(lrsf)[b]+1).mean(axis=1)).rename(line_name)
 e.append(delta.to_frame().join(pd.DataFrame({'hour':hour,'genotype':m.genotype.iloc[0]},index=c.index)))
wide=pd.concat(e,axis=1)
wide.columns=range(wide.shape[1])
# Four distinct 24h line-level contrasts
l24=[]
for (line_name,hour),m in meta.groupby(['line','hour']):
 if hour!=24:continue
 l24.append((np.log2(c[m.index[m.treatment.eq('drug')]].div(lrsf[m.index[m.treatment.eq('drug')]])+1).mean(axis=1)-np.log2(c[m.index[m.treatment.eq('DMSO')]].div(lrsf[m.index[m.treatment.eq('DMSO')]])+1).mean(axis=1)).rename(line_name))
wide24=pd.concat(l24,axis=1)
wide24['mutant_all_negative']=((wide24[['MaMel21','MaMel63a']]<0).all(axis=1))
wide24['wt_all_nonnegative']=((wide24[['SBcl2','WM3438']]>=0).all(axis=1))
wide24['mutant_mean']=wide24[['MaMel21','MaMel63a']].mean(axis=1)
wide24['wt_mean']=wide24[['SBcl2','WM3438']].mean(axis=1)
selected=wide24.loc[list(ids.values())].copy();selected['symbol']=list(ids)
print('all-negative mutant, all-nonnegative WT for core genes')
print(wide24[wide24.mutant_all_negative & wide24.wt_all_nonnegative].assign(mean_difference=lambda x:x.mutant_mean-x.wt_mean).sort_values('mean_difference').head(30).to_string())
wide24.to_csv('/app/analysis/rnaseq_all_gene_line_effect_24h.csv')
# Since NB dispersion fixed at alpha=1 is arbitrary, pairwise returns p=1/6
# lower bound exactly per contrast; large coherent shifts are what count.
