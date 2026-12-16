#!/usr/bin/env python3
"""Wakefield ABF colocalization of GTEx v6 aortic CACNA1C eQTLs with BP GWAS."""
import pandas as pd,numpy as np,json
from scipy import stats
root='/app/analysis/data/'
e=pd.read_csv(root+'gtex_v6_aorta_CACNA1C_all_associations.tsv',sep='\t')
parts=e.SNP.str.split('_',expand=True); e['pos']=parts[1].astype(int); e['ref']=parts[2].str.upper(); e['alt']=parts[3].str.upper(); e['se']=np.abs(e.beta/e['t-stat'])
names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
def logabf(beta,se,prior_sd):
 v=se**2; w=prior_sd**2
 return 0.5*np.log(v/(v+w))+0.5*beta**2*w/(v*(v+w))
def coloc(m,prior_bp,prior_eqtl,p1=1e-4,p2=1e-4,p3=1e-4,p4=1e-4):
 l1=logabf(m.gwas_beta.values,m.gwas_se.values,prior_bp); l2=logabf(m.eqtl_beta.values,m.eqtl_se.values,prior_eqtl)
 s1=l1.sum(); s2=l2.sum(); s4=(l1+l2).sum(); p0=1-p1-p2-p3-p4
 lp={'H0':np.log(p0),'H1':np.log(p1)+s1,'H2':np.log(p2)+s2,'H3':np.log(p3)+s1+s2,'H4':np.log(p4)+s4}
 mx=max(lp.values()); pp={k:np.exp(v-mx) for k,v in lp.items()}; z=sum(pp.values()); return {k:v/z for k,v in pp.items()}
out={}
for trait in ['SBP','DBP','PP']:
 p=root+f'gwas_CACNA1C_{trait}_hg19.tsv'; first=open(p).readline().split()[0]
 g=pd.read_csv(p,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names)
 g['pos']=g.MarkerName.str.split(':').str[1].astype(int); g['a1']=g.Allele1.str.upper(); g['a2']=g.Allele2.str.upper()
 same=g.merge(e,left_on=['pos','a1','a2'],right_on=['pos','ref','alt'])
 flip=g.merge(e,left_on=['pos','a1','a2'],right_on=['pos','alt','ref']); flip['beta']=-flip.beta
 m=pd.concat([same,flip],ignore_index=True).drop_duplicates(subset=['pos','ref','alt'])
 m=m.replace([np.inf,-np.inf],np.nan).dropna(subset=['Effect','StdErr','beta','se']); m=m[(m.StdErr>0)&(m.se>0)]
 m['gwas_beta']=m.Effect; m['gwas_se']=m.StdErr; m['eqtl_beta']=m.beta; m['eqtl_se']=m.se
 print('\n',trait,'shared variants',len(m),'GWAS lead',m.loc[m.P.idxmin(),['MarkerName','P']].to_dict(),'eQTL lead',m.loc[m['p-value'].idxmin(),['SNP','p-value']].to_dict())
 print('signed Z correlation',stats.pearsonr(m.gwas_beta/m.gwas_se,m.eqtl_beta/m.eqtl_se))
 res={}
 for pb in [0.15,0.4,1.0]:
  for pe in [0.1,0.15,0.3]:
   pp=coloc(m,pb,pe); res[f'bp{pb}_eqtl{pe}']=pp
   print(' prior SD BP',pb,'eQTL',pe,'PP.H3',round(pp['H3'],4),'PP.H4',round(pp['H4'],4))
 out[trait]={'n_shared':len(m),'results':res,'gwas_lead':m.loc[m.P.idxmin(),['MarkerName','P']].to_dict(),'eqtl_lead':m.loc[m['p-value'].idxmin(),['SNP','p-value']].to_dict()}
 m.to_csv(root+f'gtex_v6_aorta_CACNA1C_{trait}_shared.tsv',sep='\t',index=False)
json.dump(out,open('/app/analysis/results/coloc_gtex_v6_aorta.json','w'),indent=1)
