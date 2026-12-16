#!/usr/bin/env python3
import pandas as pd, numpy as np
from scipy.stats import norm, chi2
from pathlib import Path
ROOT=Path('/app');OUT=ROOT/'analysis/tables'
A=pd.read_csv(ROOT/'data/raw/GCST90038616_IL4R_pm1Mb.tsv',sep='\t')
# GTEx v8 conditionally independent IL4R eQTLs, coordinates mapped with Ensembl assembly mapper.
rows=[
 {'tissue':'Whole_Blood','variant':'rs8060025','pos_GRCh37':27327214,'gtex_ref':'T','gtex_alt':'G','gtex_slope_alt':0.183889,'gtex_se':0.014632,'gtex_p':2.5701e-32,'gtex_rank':1},
 {'tissue':'Whole_Blood','variant':'rs116949284','pos_GRCh37':27299332,'gtex_ref':'G','gtex_alt':'A','gtex_slope_alt':-0.303776,'gtex_se':0.064923,'gtex_p':3.56613e-6,'gtex_rank':2},
 {'tissue':'Lung','variant':'rs11390919','pos_GRCh37':27335598,'gtex_ref':'T','gtex_alt':'TG','gtex_slope_alt':0.104718,'gtex_se':0.019901,'gtex_p':2.22221e-7,'gtex_rank':1},
]
out=[]
for r in rows:
 a=A[(A.base_pair_location==r['pos_GRCh37'])&(A.variant_id==r['variant'])]
 if len(a)!=1: raise ValueError((r,a))
 a=a.iloc[0]
 # align GTEx alt-allele slope to the asthma effect allele
 if a.effect_allele==r['gtex_alt'] and a.other_allele==r['gtex_ref']: bx=r['gtex_slope_alt']
 elif a.effect_allele==r['gtex_ref'] and a.other_allele==r['gtex_alt']: bx=-r['gtex_slope_alt']
 else: raise ValueError((r,a[['effect_allele','other_allele']]))
 sx=r['gtex_se'];by=a.beta;sy=a.standard_error
 ratio=by/bx;se=abs(1/bx)*np.sqrt(sy**2+(by**2*sx**2)/(bx**2));p=2*norm.sf(abs(ratio/se))
 out.append({**r,'asthma_effect_allele':a.effect_allele,'asthma_other_allele':a.other_allele,
             'eQTL_beta_aligned_to_asthma':bx,'asthma_beta':by,'asthma_se':sy,'asthma_p':a.p_value,
             'Wald_ratio':ratio,'Wald_se':se,'Wald_p':p,'eQTL_F':(bx/sx)**2})
d=pd.DataFrame(out);d.to_csv(OUT/'IL4R_GTEx_tissue_Wald_MR.csv',index=False)
# Fixed-effect IVW across the two conditionally independent whole-blood signals.
w=d[d.tissue=='Whole_Blood'].copy();bx=w.eQTL_beta_aligned_to_asthma.values;by=w.asthma_beta.values;sy=w.asthma_se.values
ivw=sum(bx*by/sy**2)/sum(bx**2/sy**2);se=np.sqrt(1/sum(bx**2/sy**2));p=2*norm.sf(abs(ivw/se))
q=sum((by-bx*ivw)**2/sy**2);qp=chi2.sf(q,len(w)-1)
pd.DataFrame([{'method':'IVW_fixed_effect','tissue':'Whole_Blood','n_instruments':len(w),'beta':ivw,'se':se,'p':p,'Cochran_Q':q,'Q_df':len(w)-1,'Q_p':qp}]).to_csv(OUT/'IL4R_GTEx_whole_blood_IVW.csv',index=False)
print(d.to_string(index=False));print(pd.read_csv(OUT/'IL4R_GTEx_whole_blood_IVW.csv').to_string(index=False))
