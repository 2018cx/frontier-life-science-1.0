#!/usr/bin/env python3
"""Replicate IL4R eQTL/asthma colocalization in additional GWAS files."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import logsumexp
R=Path('/app/data/raw');O=Path('/app/analysis/tables')
E=pd.read_csv(R/'eQTLGen_IL4R_full_cis.tsv',sep='\t').drop_duplicates(['SNP','SNPPos','AssessedAllele','OtherAllele'])
E['eqtl_beta']=E.Zscore/np.sqrt(E.NrSamples);E['eqtl_se']=1/np.sqrt(E.NrSamples)
def labf(beta,se,prior):
 V=se**2;r=prior**2/(prior**2+V);return .5*(np.log1p(-r)+r*(beta/se)**2)
def logdiff(a,b):return a+np.log1p(-np.exp(b-a)) if b<=a else -np.inf
def coloc(l1,l2,p1=1e-4,p2=1e-4,p12=1e-5):
 lh=np.array([0,np.log(p1)+logsumexp(l1),np.log(p2)+logsumexp(l2),np.log(p1)+np.log(p2)+logdiff(logsumexp(l1)+logsumexp(l2),logsumexp(l1+l2)),np.log(p12)+logsumexp(l1+l2)])
 return np.exp(lh-logsumexp(lh))
def harmonize(A,idcol,poscol,ea,oa,beta,se,p,label):
 if idcol is None:
  # position + unordered allele pair
  ekey={(int(r.SNPPos),frozenset([str(r.AssessedAllele),str(r.OtherAllele)])):i for i,r in E.iterrows()}
  idx=[]
  for _,r in A.iterrows():
   idx.append(ekey.get((int(r[poscol]),frozenset([str(r[ea]),str(r[oa])]))))
  A=A.copy();A['_ei']=idx;A=A[A._ei.notna()];A['_ei']=A._ei.astype(int);M=A.merge(E,left_on='_ei',right_index=True)
 else:
  M=A.merge(E,left_on=idcol,right_on='SNP')
 same=(M.AssessedAllele==M[ea])&(M.OtherAllele==M[oa]);swap=(M.AssessedAllele==M[oa])&(M.OtherAllele==M[ea])
 M=M[same|swap].copy();M['sign']=np.where(M.AssessedAllele==M[ea],1,-1)
 M['eqtl_beta_aligned']=M.sign*M.eqtl_beta;M['eqtl_z_aligned']=M.sign*M.Zscore
 M=M.replace([np.inf,-np.inf],np.nan).dropna(subset=[beta,se,'eqtl_beta_aligned','eqtl_se']);M=M[(M[se]>0)&(M.eqtl_se>0)&(M[p]>0)]
 l1=labf(M.eqtl_beta_aligned.values,M.eqtl_se.values,.15);l2=labf(M[beta].values,M[se].values,.2)
 pp=coloc(l1,l2)
 def top(l):
  o=np.argsort(-l);c=np.cumsum(np.exp(l[o]-logsumexp(l)));n=np.searchsorted(c,.95)+1;return M.iloc[o[:n]].SNP.tolist()
 return {'study':label,'n_variants':len(M),'PP_H0':pp[0],'PP_H1':pp[1],'PP_H2':pp[2],'PP_H3':pp[3],'PP_H4':pp[4],
         'eQTL_top':M.loc[M.Pvalue.idxmin(),'SNP'],'asthma_top':M.loc[M[p].idxmin(),'SNP'],
         'eQTL_95CS_size':len(top(l1)),'asthma_95CS_size':len(top(l2)),'CS_overlap':len(set(top(l1))&set(top(l2))),
         'pearson_r_eqtl_z_asthma_z':M.eqtl_z_aligned.corr(M[beta]/M[se])},M
rows=[];merged={}
ukb=pd.read_csv(R/'GCST008916_IL4R_pm1Mb.tsv',sep=r'\s+')
multi=pd.read_csv(R/'GCST90018795_IL4R_pm1Mb.tsv',sep='\t')
for args in [(ukb,'SNP','BP','A1','A2','BETA','SE','P','GCST008916_UKB'),
             (multi,None,'base_pair_location','effect_allele','other_allele','beta','standard_error','p_value','GCST90018795_multi')]:
 r,M=harmonize(*args);rows.append(r);merged[args[-1]]=M
out=pd.DataFrame(rows);out.to_csv(O/'IL4R_coloc_replication.csv',index=False)
for k,M in merged.items():M.to_csv(O/f'IL4R_{k}_eQTLGen_harmonized.csv',index=False)
print(out.to_string(index=False))
