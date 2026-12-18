#!/usr/bin/env python3
import json, math
import numpy as np, pandas as pd, pysam
from pyliftover import LiftOver
from scipy.stats import norm
VCF='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz'
# Inputs already extracted from the primary eQTLGen and FinnGen tables.
x=pd.read_csv('/app/analysis/data/eqtlgen_IL4R_FDR005.tsv',sep='\t')
lo=LiftOver('/app/analysis/data/hg19ToHg38.over.chain.gz')
x['pos38']=[lo.convert_coordinate('chr16',int(p))[0][1] for p in x.SNPPos]
fg=pd.read_csv('/app/analysis/data/finngen_R12_J10_ASTHMA_EXMORE_IL4R_region.tsv',sep='\t')
# Exact-position/allele match to FinnGen. Outcome effect allele is FINNGEN ALT.
matched=[]; mrows=[]
for i,r in x.iterrows():
 y=fg[(fg.pos==r.pos38)&fg.ref.isin([r.AssessedAllele,r.OtherAllele])&fg.alt.isin([r.AssessedAllele,r.OtherAllele])&(fg.ref!=fg.alt)]
 if len(y):
  y=y.iloc[0]; matched.append(i); mrows.append(y.to_dict())
x=x.loc[matched].reset_index(drop=True); ydf=pd.DataFrame(mrows)
# Convert eQTLGen Z to a standardized-expression beta: Z = beta / SE, SE = 1/sqrt(2pqN).
# Sign is oriented to the FinnGen ALT allele.
sign=np.where(x.AssessedAllele.values==ydf.alt.values,1,-1)
p=ydf.af_alt.values
denom=np.sqrt(2*p*(1-p)*x.NrSamples.values)
x['beta_eqtl_SD']=sign*x.Zscore.values/denom
x['se_eqtl_SD']=1/denom
x['asthma_beta']=ydf.beta.values; x['asthma_se']=ydf.se.values; x['asthma_p']=ydf.pval.values
x['finngen_alt']=ydf.alt.values; x['finngen_ref']=ydf.ref.values
# Fetch the full IL4R region once from the 1000 Genomes high-coverage VCF and use EUR unrelated reference samples for LD.
panel=pd.read_csv('/app/analysis/data/1000G_samples.panel',sep='\t'); eur=set(panel.loc[panel.super_pop=='EUR','sample'])
vf=pysam.VariantFile(VCF); idx=[i for i,s in enumerate(vf.header.samples) if s in eur]
bypos={int(pos):[] for pos in x.pos38.unique()}; dose={}
for rec in vf.fetch('chr16',int(x.pos38.min())-1,int(x.pos38.max())+1):
 if rec.pos not in bypos: continue
 for i,r in x[x.pos38==rec.pos].iterrows():
  alleles=set([rec.ref]+list(rec.alts))
  if set([r.AssessedAllele,r.OtherAllele])==alleles and len(alleles)==2:
   d=np.empty(len(idx),dtype=float)
   for j,k in enumerate(idx):
    gt=rec.samples[vf.header.samples[k]]['GT']; d[j]=sum(1 for z in gt if z==1)
   dose[i]=d
# Keep variants with measured 1000G genotypes and genome-wide-significant eQTL association.
g=x[(x.Pvalue<5e-8)&x.index.isin(dose)].copy().sort_values('Pvalue')
# Greedy clumping in decreasing eQTL strength at r2<0.001.
D=np.array([dose[i] for i in g.index]); R=np.corrcoef(D); R2=R*R
# A cleaner max LD-to-earlier-selected calculation.
selected=[]; recs=[]
for j in range(len(g)):
 mx=float(np.max(R2[j,selected])) if selected else 0.0
 keep=mx<0.001
 if keep: selected.append(j)
 recs.append((g.iloc[j].SNP,int(g.iloc[j].pos38),float(g.iloc[j].Pvalue),mx,keep))
pd.DataFrame(recs,columns=['SNP','pos38','P_eqtl','max_r2_prior_selected','selected']).to_csv('/app/analysis/results/eqtlgen_1000g_clumping.tsv',sep='\t',index=False)
I=g.iloc[selected].copy()
# Wald ratios and first-order IVW. Each beta_x is per expression SD; beta_y is log odds per allele.
I['ratio']=I.asthma_beta/I.beta_eqtl_SD
# Exposure uncertainty is tiny (F~Z^2) but is retained via first-order propagation.
I['ratio_se']=np.sqrt((I.asthma_beta*I.se_eqtl_SD/I.beta_eqtl_SD**2)**2 + (I.asthma_se/I.beta_eqtl_SD)**2)
I['ratio_p']=2*norm.sf(np.abs(I.ratio/I.ratio_se))
w=1/I.ratio_se**2; b=float(np.sum(w*I.ratio)/np.sum(w)); se=float(np.sqrt(1/np.sum(w)))
Q=float(np.sum(w*(I.ratio-b)**2)); df=len(I)-1; Qp=float(1-norm.cdf(0)) if False else None
from scipy.stats import chi2
Qp=float(chi2.sf(Q,df)) if df>0 else None
# Multiplicative random-effects heterogeneity inflation (only if Q exceeds df).
phi=max(1,Q/df) if df>0 else 1
se_re=se*math.sqrt(phi)
out={
 'variants':{'FDR_significant_IL4R':len(x),'genome_wide_significant':int((x.Pvalue<5e-8).sum()),'with_1000G_EUR_genotypes':int((x.index.isin(dose)).sum()),'independent_r2_lt_0_001':len(I)},
 'instruments':[{'SNP':r.SNP,'pos38':int(r.pos38),'Z_eqtl':float(r.Zscore),'P_eqtl':float(r.Pvalue),'beta_expr_SD':float(r.beta_eqtl_SD),'se_expr':float(r.se_eqtl_SD),'asthma_logOR':float(r.asthma_beta),'asthma_se':float(r.asthma_se),'wald_OR_per_SD':float(math.exp(r.ratio)),'wald_ci_low':float(math.exp(r.ratio-1.96*r.ratio_se)),'wald_ci_high':float(math.exp(r.ratio+1.96*r.ratio_se)),'wald_p':float(r.ratio_p)} for r in I.itertuples()],
 'weight_shares':[float(z) for z in (w/np.sum(w))],
 'ivw':{'logOR_per_SD':b,'se_fixed':se,'OR':float(math.exp(b)),'ci_low':float(math.exp(b-1.96*se)),'ci_high':float(math.exp(b+1.96*se)),'p_fixed':float(2*norm.sf(abs(b/se))),'Q':Q,'Q_df':df,'Q_p':Qp,'phi_random_effect':phi,'se_random_effect':se_re,'p_random_effect':float(2*norm.sf(abs(b/se_re))),'OR_random_effect':float(math.exp(b)),'ci_low_random_effect':float(math.exp(b-1.96*se_re)),'ci_high_random_effect':float(math.exp(b+1.96*se_re))}
}
open('/app/analysis/results/eqtlgen_mr_summary.json','w').write(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
