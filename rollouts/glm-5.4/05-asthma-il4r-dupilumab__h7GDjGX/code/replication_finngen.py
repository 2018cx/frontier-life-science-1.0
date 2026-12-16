import pandas as pd,numpy as np,json
from scipy.stats import norm
from pathlib import Path
B=Path('/app/analysis')
def logsum(x):
 x=np.asarray(x,float);mx=x.max();return mx+np.log(np.exp(x-mx).sum())
def logdiff(x,y):
 mx=max(x,y);return mx+np.log(np.exp(x-mx)-np.exp(y-mx))
def labf(z,V,sd_prior):
 r=sd_prior**2/(sd_prior**2+V);return .5*(np.log(1-r)+r*z*z)
def sdY_est(V,maf,N):
 one=1/V;nvx=2*N*maf*(1-maf);cf=np.sum(nvx*one)/np.sum(one**2)
 if cf<=0:raise ValueError('negative sdY')
 return np.sqrt(cf)
def coloc(m,tissue):
 m=m.dropna(subset=['beta','se','beta_d','se_d']).copy();m=m[(m.se>0)&(m.se_d>0)&m.maf.between(1e-6,1-1e-6)&m.maf_d.between(1e-6,1-1e-6)].drop_duplicates(['chrom','pos','alt'])
 sdY=sdY_est(m.se.values**2,m.maf.values,510 if tissue=='lung' else 670)
 l1=labf((m.beta/m.se).values,m.se.values**2,.15*sdY);l2=labf((m.beta_d/m.se_d).values,m.se_d.values**2,.2)
 lsum=l1+l2;p1=p2=1e-4;p12=1e-5
 if len(m)*p1>=1:p1=1/(len(m)+1)
 if len(m)*p2>=1:p2=1/(len(m)+1)
 if len(m)*p12>=1:p12=1/(len(m)+1)
 lH=[0,np.log(p1)+logsum(l1),np.log(p2)+logsum(l2),np.log(p1)+np.log(p2)+logdiff(logsum(l1)+logsum(l2),logsum(lsum)),np.log(p12)+logsum(lsum)]
 pp=np.exp(lH-logsum(lH));m['lABF_eQTL']=l1;m['lABF_GWAS']=l2;m['SNP.PP.H4']=np.exp(lsum-logsum(lsum))
 return m,{'nsnps':len(m),'sdY_eQTL':sdY,'PP.H0':pp[0],'PP.H1':pp[1],'PP.H2':pp[2],'PP.H3':pp[3],'PP.H4':pp[4]}
f=pd.read_csv(B/'finngen_J10_ASTHMA_matched_region.tsv',sep='\t')
f=f.rename(columns={'beta':'beta_d','sebeta':'se_d','pval':'p_d','maf':'maf_d','variant_id':'variant_id'})
f['pos']=f.variant_id.str.split(':').str[1].astype(int)
f['chrom']='16'
res={}
for tissue in ['lung','blood']:
 e=pd.read_csv(B/f'gtex_{tissue}_IL4R_eqtl.tsv',sep='\t');e['chrom']=e.chrom.astype(str);e['variant_id']=e.chrom+':'+e.pos.astype(str)+':'+e.ref+':'+e.alt
 m=e.merge(f,on=['variant_id','chrom','pos'],how='inner',suffixes=('','_f'))
 print(tissue,'matched FinnGen',len(m))
 top=m.sort_values('pvalue').iloc[0];b=top.beta_d/top.beta;se=top.se_d/abs(top.beta)
 res[tissue+'_lead']={'rsid':top.rsid,'F':top.beta**2/top.se**2,'eQTL_beta':top.beta,'eQTL_p':top.pvalue,'FinnGen_beta_per_ALT':top.beta_d,'FinnGen_se':top.se_d,'FinnGen_p':top.p_d,'Wald_logOR':b,'Wald_SE':se,'Wald_p':2*norm.sf(abs(b/se)),'Wald_OR':np.exp(b),'Wald_OR_CI':[np.exp(b-1.96*se),np.exp(b+1.96*se)]}
 for window in [None,20000,50000]:
  w=m if window is None else m[abs(m.pos-top.pos)<=window];name='full_region' if window is None else f'lead_{window}bp'
  ww,s=coloc(w,tissue);res[tissue+'_'+name]=s;ww.sort_values('SNP.PP.H4',ascending=False).to_csv(B/f'coloc_{tissue}_FinnGen_{name}.tsv',sep='\t',index=False)
  print(tissue,name,s)
(B/'finngen_lead_and_coloc_results.json').write_text(json.dumps(res,default=lambda x:float(x),indent=2))
print(json.dumps(res,default=lambda x:float(x),indent=2))
