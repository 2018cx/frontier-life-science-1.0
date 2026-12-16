import pandas as pd, numpy as np, json, math
from scipy.special import ndtri
from scipy.stats import norm
from pathlib import Path
BASE=Path('/app/analysis')
cols=['gene_id','chrom','pos','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','trait_object','gene_id2','median_tpm','rsid']
eq={}
for tissue in ['lung','blood']:
    d=pd.read_csv(BASE/f'gtex_{tissue}_region_allgenes.tsv',sep='\t',names=cols)
    d=d[(d.gene_id=='ENSG00000077238') & (d.type=='SNP')].copy()
    d['z']=d.beta/d.se
    eq[tissue]=d
    d.to_csv(BASE/f'gtex_{tissue}_IL4R_eqtl.tsv',sep='\t',index=False)
    print('\n',tissue,'top IL4R eQTLs')
    print(d.sort_values('pvalue').head(8)[['rsid','pos','ref','alt','maf','beta','se','pvalue']].to_string(index=False))
# GCST harmonized: OR, SE, EAF, P, rsid, CI upper/lower. Convert OR to log OR.
g=pd.read_csv(BASE/'GCST90476024_IL4R_region.tsv',sep='\t',header=None,names=['chrom','pos','effect','other','OR','se','EAF','p','rsid','ci_upper','ci_lower','alt','n','case_af','num_cases','control_af','num_controls','r2','q_pval','i2','direction','hm_coord','hm_code','variant_id'])
g['beta']=np.log(g.OR)
ci_se=(np.log(g.ci_upper)-np.log(g.ci_lower))/(2*norm.ppf(0.975))
g['se_coloc']=g.se.fillna(ci_se)
g['maf_coloc']=np.minimum(g.EAF,1-g.EAF)
print('\nGWAS SE available',g.se.notna().sum(),'of',len(g),'CI SE median',g.se_coloc.median())
# Match on position and allele pair, then orient disease beta to GTEx ALT.
def match(e):
    keys=g[['chrom','pos','effect','other','beta','se_coloc','p','rsid','EAF','maf_coloc','OR','ci_upper','ci_lower']].copy()
    keys=keys.rename(columns={'pos':'pos_d','effect':'effect_d','other':'other_d','beta':'beta_d_raw','se_coloc':'se_d','p':'p_d','rsid':'rsid_d','EAF':'EAF_d','maf_coloc':'maf_d'})
    m=e.merge(keys,left_on=['chrom','pos'],right_on=['chrom','pos_d'],how='inner')
    ok=(((m.ref==m.other_d)&(m.alt==m.effect_d))|((m.ref==m.effect_d)&(m.alt==m.other_d)))
    m=m[ok].copy()
    m['flip']=m.effect_d!=m.alt
    m['beta_d']=np.where(m.flip,-m.beta_d_raw,m.beta_d_raw)
    return m
matches={t:match(d) for t,d in eq.items()}
for t,m in matches.items():
    print(t,'matched',len(m),'lead rows')
    lead=m.sort_values('pvalue').head(10)
    print(lead[['rsid','pos','alt','beta','se','pvalue','beta_d','se_d','p_d']].to_string(index=False))
    m.to_csv(BASE/f'matched_{t}_GCST90476024.tsv',sep='\t',index=False)
# Single instrument Wald ratio and F statistics for top eQTL in each tissue.
def logsum(x):
    x=np.asarray(x,float);mx=x.max();return mx+np.log(np.exp(x-mx).sum())
def logdiff(x,y):
    mx=max(x,y);return mx+np.log(np.exp(x-mx)-np.exp(y-mx))
def labf_est(z,V,sd_prior):
    r=sd_prior**2/(sd_prior**2+V)
    return .5*(np.log(1-r)+r*z*z)
def sdY_est(V,maf,N):
    oneover=1/V;nvx=2*N*maf*(1-maf)
    cf=np.sum(nvx*oneover)/np.sum(oneover**2)
    if cf<=0: raise ValueError('negative sdY estimate')
    return np.sqrt(cf)
def coloc(m,tissue):
    m=m.dropna(subset=['beta','se','beta_d','se_d']).copy()
    m=m[(m.se>0)&(m.se_d>0)&m.maf.between(1e-6,1-1e-6)&m.maf_d.between(1e-6,1-1e-6)].copy()
    m=m.drop_duplicates(['chrom','pos','alt'])
    N=510 if tissue=='lung' else 670
    sdY=sdY_est(m.se.values**2,m.maf.values,N)
    l1=labf_est((m.beta/m.se).values,m.se.values**2,.15*sdY)
    s=36823/435101
    l2=labf_est((m.beta_d/m.se_d).values,m.se_d.values**2,.2)
    p1=p2=1e-4;p12=1e-5
    if len(m)*p1>=1:p1=1/(len(m)+1)
    if len(m)*p2>=1:p2=1/(len(m)+1)
    if len(m)*p12>=1:p12=1/(len(m)+1)
    lsum=l1+l2
    lH=[0,np.log(p1)+logsum(l1),np.log(p2)+logsum(l2),np.log(p1)+np.log(p2)+logdiff(logsum(l1)+logsum(l2),logsum(lsum)),np.log(p12)+logsum(lsum)]
    pp=np.exp(lH-logsum(lH))
    m['lABF_eQTL']=l1;m['lABF_GWAS']=l2;m['SNP.PP.H4']=np.exp(lsum-logsum(lsum))
    return m,{'nsnps':len(m),'sdY_eQTL':sdY,'PP.H0':pp[0],'PP.H1':pp[1],'PP.H2':pp[2],'PP.H3':pp[3],'PP.H4':pp[4]},dict(p1=p1,p2=p2,p12=p12)
results={}
for t,m in matches.items():
    top=m.sort_values('pvalue').iloc[0]
    # Outcome = asthma (log OR), exposure = IL4R expression. Wald ratio = beta_outcome/beta_exposure.
    b=top.beta_d/top.beta;se=abs(1/top.beta)*top.se_d;p=2*norm.sf(abs(b/se));F=top.beta**2/top.se**2
    results[t+'_lead']={'rsid':top.rsid,'variant':f"{top.chrom}:{top.pos}:{top.ref}:{top.alt}",'eQTL_beta':top.beta,'eQTL_se':top.se,'eQTL_p':top.pvalue,'F':F,'GWAS_OR_per_GWAS_effect':top.OR,'GWAS_beta_per_eQTL_ALT':top.beta_d,'GWAS_se':top.se_d,'GWAS_p':top.p_d,'Wald_logOR':b,'Wald_SE':se,'Wald_p':p,'Wald_OR':np.exp(b),'Wald_OR_CI':[np.exp(b-1.96*se),np.exp(b+1.96*se)]}
    for window in [None,20000,50000]:
        if window is None: w=m;name='full_region'
        else:
            center=top.pos;w=m[abs(m.pos-center)<=window];name=f'lead_{window}bp'
        ww,s,pr=coloc(w,t);results[t+'_'+name]=s
        ww.sort_values('SNP.PP.H4',ascending=False).to_csv(BASE/f'coloc_{t}_{name}.tsv',sep='\t',index=False)
        print(t,name,s)
print(json.dumps(results,default=lambda x:float(x),indent=2))
(BASE/'genetic_lead_and_coloc_results.json').write_text(json.dumps(results,default=lambda x:float(x),indent=2))
