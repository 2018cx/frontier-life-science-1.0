#!/usr/bin/env python3
import pandas as pd,numpy as np,json
root='/app/analysis/data/'
e=pd.read_csv(root+'gtex_v6_aorta_CACNA1C_all_associations.tsv',sep='\t'); p=e.SNP.str.split('_',expand=True); e['pos']=p[1].astype(int); e['ref']=p[2].str.upper(); e['alt']=p[3].str.upper(); e['se']=np.abs(e.beta/e['t-stat'])
names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
def logabf(beta,se,ps): v=se**2;w=ps**2;return .5*np.log(v/(v+w))+.5*beta**2*w/(v*(v+w))
def coloc(m,pb,pe,priors=(1e-4,1e-4,1e-4,1e-4)):
 l1=logabf(m.gwas_beta.values,m.gwas_se.values,pb);l2=logabf(m.eqtl_beta.values,m.eqtl_se.values,pe);p1,p2,p3,p4=priors;p0=1-sum(priors)
 lp=[np.log(p0),np.log(p1)+l1.sum(),np.log(p2)+l2.sum(),np.log(p3)+l1.sum()+l2.sum(),np.log(p4)+(l1+l2).sum()];mx=max(lp);q=np.exp(np.array(lp)-mx);return dict(zip(['H0','H1','H2','H3','H4'],q/q.sum()))
out={}
for trait in ['SBP','DBP','PP']:
 f=root+f'gwas_CACNA1C_{trait}_hg19.tsv';first=open(f).readline().split()[0];g=pd.read_csv(f,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names);g['pos']=g.MarkerName.str.split(':').str[1].astype(int);g['a1']=g.Allele1.str.upper();g['a2']=g.Allele2.str.upper()
 same=g.merge(e,left_on=['pos','a1','a2'],right_on=['pos','ref','alt']);flip=g.merge(e,left_on=['pos','a1','a2'],right_on=['pos','alt','ref']);flip['beta']=-flip.beta;m=pd.concat([same,flip]).drop_duplicates(subset=['pos','ref','alt']);m=m.replace([np.inf,-np.inf],np.nan).dropna(subset=['Effect','StdErr','beta','se']);m=m[(m.StdErr>0)&(m.se>0)];m['gwas_beta']=m.Effect;m['gwas_se']=m.StdErr;m['eqtl_beta']=m.beta;m['eqtl_se']=m.se
 lead=int(m.sort_values('P').pos.iloc[0]); out[trait]={}
 for half in [100000,250000,500000]:
  z=m[(m.pos>=lead-half)&(m.pos<=lead+half)]
  print('\n',trait,'lead',lead,'half-window',half,'n',len(z),'eQTL min p',z['p-value'].min())
  for pb in [.4,1.0,2.0]:
   for pe in [.15,.3]:
    pp=coloc(z,pb,pe);out[trait][f'{half}_{pb}_{pe}']=pp;print(' BP priorSD',pb,'eQTL',pe,'H1',f"{pp['H1']:.3g}",'H2',f"{pp['H2']:.3g}",'H3',f"{pp['H3']:.3g}",'H4',f"{pp['H4']:.3g}")
json.dump(out,open('/app/analysis/results/coloc_gtex_v6_aorta_windows.json','w'),indent=1)
