from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import logsumexp
T=Path('analysis/tables'); key=['pos','ref','alt']; cols='gene chrom pos ref alt variant n maf p beta se typ ac an r2 obj gene2 tpm rsid'.split(); datasets={'QTD000266':'liver','QTD000136':'coronary','QTD000131':'aorta','QTD000256':'left ventricle'}
def coloc(a,b,A=.04,B=.04):
 def lbf(d,W):
  v=d.se**2;return .5*(np.log(v/(v+W))+(d.beta/d.se)**2*W/(v+W))
 l1,l2=lbf(a,A),lbf(b,B); s1,s2,s4=logsumexp(l1),logsumexp(l2),logsumexp(l1+l2); s3=s1+s2+np.log1p(-np.exp(s4-s1-s2));
 return [np.round(np.exp(ls-logsumexp(ls)),6).tolist() for p12 in [1e-6,1e-5,1e-4] for ls in [np.array([0,s1+np.log(1e-4),s2+np.log(1e-4),s3+np.log(1e-8),s4+np.log(p12)])]]
F={}
for k in ['FIN_LDL','I9_CORATHER','I9_CHD']:
 d=pd.read_csv(T/(k+'.tsv'),sep='\t').rename(columns={'sebeta':'se','pval':'p'}); F[k]=d[(d.af_alt.between(.01,.99))][key+['p','beta','se']]
for q,tissue in datasets.items():
 a=pd.read_csv(T/(q+'_ACLY.tsv'),sep='\t',names=cols); a=a[a.maf.ge(.01)&~a.duplicated(key,keep=False)]; print(tissue,'cis rows',len(a),'min',a.nsmallest(1,'p')[['rsid','p','maf']].values.tolist());
 print('selected variants',a[a.rsid.isin(['rs2304496','rs12939810','rs2353029','rs9905315'])][['rsid',*key,'beta','se','p']].to_dict('records'))
 for k,b in F.items():
  d=a[key+['p','beta','se']].merge(b,on=key,suffixes=('_q','_g'),validate='1:1');
  for h in [100000,500000]:
   z=d[d.pos.between(41866916-h,41930551+h)]; l=z[['beta_q','se_q']].set_axis(['beta','se'],axis=1);r=z[['beta_g','se_g']].set_axis(['beta','se'],axis=1)
   print('coloc',tissue,k,h,len(z),coloc(l,r))
if all((T/(q+'_LDLR.tsv')).exists() for q in F):
 Y=[]
 for k in ('FIN_LDL','I9_CORATHER','I9_CHD'):
  x=pd.read_csv(T/(k+'_LDLR.tsv'),sep='\t');x=x[x.af_alt.between(.01,.99)];Y.append(x)
 z=Y[0].merge(Y[1],on=key,suffixes=('_ldl','_cad'));print('LDLR positive control rows',len(z),z.nsmallest(1,'pval_ldl')[key+['rsids','beta_ldl','pval_ldl','beta_cad','pval_cad']].to_dict('records')); print('LDLR coloc LDL vs atherosclerosis',coloc(z[['beta_ldl','sebeta_ldl']].set_axis(['beta','se'],axis=1),z[['beta_cad','sebeta_cad']].set_axis(['beta','se'],axis=1)))
