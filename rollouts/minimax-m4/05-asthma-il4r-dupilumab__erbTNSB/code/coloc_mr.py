#!/usr/bin/env python3
"""Colocalization and cis-MR for IL4R expression and asthma summary statistics."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import logsumexp
ROOT=Path('/app'); RAW=ROOT/'data/raw'; OUT=ROOT/'analysis/tables'; OUT.mkdir(parents=True,exist_ok=True)

A=pd.read_csv(RAW/'GCST90038616_IL4R_pm1Mb.tsv',sep='\t')
E=pd.read_csv(RAW/'eQTLGen_IL4R_full_cis.tsv',sep='\t')
A=A[A.variant_id.notna()].copy(); A['variant_id']=A.variant_id.astype(str)
A=A.drop_duplicates(['variant_id','base_pair_location','effect_allele','other_allele'])
E=E.drop_duplicates(['SNP','SNPPos','AssessedAllele','OtherAllele'])
M=A.merge(E,left_on='variant_id',right_on='SNP',how='inner',suffixes=('_asthma','_eqtl'))
# Align the eQTL effect to the asthma effect allele.
same=(M.AssessedAllele==M.effect_allele)&(M.OtherAllele==M.other_allele)
swap=(M.AssessedAllele==M.other_allele)&(M.OtherAllele==M.effect_allele)
M['allele_sign']=np.where(same,1,np.where(swap,-1,0))
M=M[M.allele_sign!=0].copy()
M['eqtl_z']=M.allele_sign*M.Zscore
M['eqtl_beta']=M.eqtl_z/np.sqrt(M.NrSamples)
M['eqtl_se']=1/np.sqrt(M.NrSamples)
M=M.replace([np.inf,-np.inf],np.nan).dropna(subset=['beta','standard_error','eqtl_beta','eqtl_se'])
M=M[(M.standard_error>0)&(M.eqtl_se>0)&(M.p_value>0)&(M.Pvalue>0)]
M=M.sort_values('base_pair_location').reset_index(drop=True)
M.to_csv(OUT/'IL4R_asthma_eQTLGen_harmonized.csv',index=False)

cases=56087; controls=428511; N=cases+controls; s=cases/N
sdY_asthma=np.sqrt(s*(1-s))

def labf(beta,se,sd_prior):
    V=se**2; r=sd_prior**2/(sd_prior**2+V); z=beta/se
    return 0.5*(np.log1p(-r)+r*z**2)

def logdiffexp(a,b):
    if b>a: return -np.inf
    return a+np.log1p(-np.exp(b-a))

def coloc(l1,l2,p1=1e-4,p2=1e-4,p12=1e-5):
    n=len(l1)
    if n*p1>=1:p1=1/(n+1)
    if n*p2>=1:p2=1/(n+1)
    if n*p12>=1:p12=1/(n+1)
    ls=l1+l2
    lh=np.array([0,np.log(p1)+logsumexp(l1),np.log(p2)+logsumexp(l2),
                 np.log(p1)+np.log(p2)+logdiffexp(logsumexp(l1)+logsumexp(l2),logsumexp(ls)),
                 np.log(p12)+logsumexp(ls)])
    pp=np.exp(lh-logsumexp(lh))
    return pp

def cs(pp,ids,level=0.95):
    o=np.argsort(-pp); c=np.cumsum(pp[o]); n=np.searchsorted(c,level)+1
    return [ids[i] for i in o[:n]],o

def run(label,l1,l2,ids):
    pp=coloc(l1,l2)
    p1=np.exp(l1-logsumexp(l1)); p2=np.exp(l2-logsumexp(l2)); p4=np.exp(l1+l2-logsumexp(l1+l2))
    c1,o1=cs(p1,ids);c2,o2=cs(p2,ids);c4,o4=cs(p4,ids)
    return {'analysis':label,'n_variants':len(ids),'PP_H0':pp[0],'PP_H1':pp[1],'PP_H2':pp[2],'PP_H3':pp[3],'PP_H4':pp[4],
            'eQTL_95credible_set_size':len(c1),'asthma_95credible_set_size':len(c2),'shared_H4_95credible_set_size':len(c4),
            'credible_set_overlap_eQTL_asthma':len(set(c1)&set(c2)),
            'top_eQTL_variant':ids[o1[0]],'top_asthma_variant':ids[o2[0]],'top_shared_variant':ids[o4[0]]}, (p1,p2,p4,c1,c2,c4)

# Primary: normalized expression and linear-probability asthma beta with trait SD.
l_e=labf(M.eqtl_beta.values,M.eqtl_se.values,0.15*1.0)
l_a=labf(M.beta.values,M.standard_error.values,0.15*sdY_asthma)
primary,post=run('primary_quant_sdY_estimated',l_e,l_a,M.variant_id.values)
# Approximate log-odds conversion of the linear-probability GWAS.
scale=1/(s*(1-s))
l_a_cc=labf(M.beta.values*scale,M.standard_error.values*scale,0.2)
cc,post_cc=run('asthma_approx_logit_case_control_prior',l_e,l_a_cc,M.variant_id.values)
rows=[primary,cc]
# Prior and scale sensitivity
for p12 in [1e-6,1e-4,1e-3]:
    pp=coloc(l_e,l_a,p12=p12);rows.append({'analysis':f'primary_p12_{p12:g}','n_variants':len(M),'PP_H0':pp[0],'PP_H1':pp[1],'PP_H2':pp[2],'PP_H3':pp[3],'PP_H4':pp[4]})
for sd in [0.2,0.5,1.0]:
    pp=coloc(l_e,labf(M.beta.values,M.standard_error.values,0.15*sd));rows.append({'analysis':f'primary_asthma_sdY_{sd:g}','n_variants':len(M),'PP_H0':pp[0],'PP_H1':pp[1],'PP_H2':pp[2],'PP_H3':pp[3],'PP_H4':pp[4]})
pd.DataFrame(rows).to_csv(OUT/'IL4R_coloc_posteriors.csv',index=False)
# Variant-level posterior probabilities
p1,p2,p4,c1,c2,c4=post
V=M[['variant_id','base_pair_location','effect_allele','other_allele','effect_allele_frequency','beta','standard_error','p_value','eqtl_beta','eqtl_se','Pvalue','NrSamples']].copy()
V['eQTL_PP_H1']=p1;V['asthma_PP_H1']=p2;V['shared_PP_H4']=p4
V['in_eQTL_95CS']=V.variant_id.isin(c1);V['in_asthma_95CS']=V.variant_id.isin(c2);V['in_shared_H4_95CS']=V.variant_id.isin(c4)
V.sort_values('shared_PP_H4',ascending=False).to_csv(OUT/'IL4R_coloc_variant_posteriors.csv',index=False)
V.sort_values('shared_PP_H4',ascending=False).head(25).to_csv(OUT/'IL4R_coloc_top25_shared_variants.csv',index=False)

# Wald-ratio MR for the strongest eQTLGen variant, aligned to its assessed allele.
def wald(row,label):
    bx=row.eqtl_beta; by=row.beta; sy=row.standard_error; sx=row.eqtl_se
    ratio=by/bx
    # first-order delta method; exposure and outcome samples are treated as independent
    se_ratio=abs(1/bx)*np.sqrt(sy**2+(by**2*sx**2)/(bx**2))
    z=ratio/se_ratio
    from scipy.stats import norm
    p=2*norm.sf(abs(z))
    return {'instrument':label,'variant':row.variant_id,'position_GRCh37':int(row.base_pair_location),
            'asthma_effect_allele':row.effect_allele,'eQTL_effect_allele':row.AssessedAllele,
            'eQTL_beta_aligned':bx,'eQTL_se':sx,'eQTL_F':(bx/sx)**2,'asthma_beta':by,'asthma_se':sy,
            'Wald_ratio_asthma_per_1SD_expression':ratio,'Wald_ratio_se':se_ratio,'Wald_ratio_p':p}
lead=M.loc[M.Pvalue.idxmin()]
mr=[wald(lead,'eQTLGen_lead')]
pd.DataFrame(mr).to_csv(OUT/'IL4R_primary_Wald_MR.csv',index=False)
# Merge diagnostics
diag={'asthma_rows':len(A),'eQTLGen_rows':len(E),'rsID_overlap_before_allele_alignment':len(A.merge(E,left_on='variant_id',right_on='SNP')),
      'harmonized_variants':len(M),'same_allele_orientation':int((M.allele_sign==1).sum()),'swapped_allele_orientation':int((M.allele_sign==-1).sum()),
      'cases':cases,'controls':controls,'asthma_sdY':sdY_asthma,'primary':primary,'case_control_approx':cc,
      'primary_credible_sets':{'eQTL':c1,'asthma':c2,'shared_H4':c4}}
json.dump(diag,open(OUT/'IL4R_coloc_diagnostics.json','w'),indent=2)
print(json.dumps(diag,indent=2))
