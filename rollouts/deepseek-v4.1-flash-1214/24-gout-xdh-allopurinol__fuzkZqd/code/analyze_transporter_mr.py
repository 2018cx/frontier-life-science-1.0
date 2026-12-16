import pandas as pd,numpy as np,math,json
from scipy import stats
ucols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','variant_id','rsid','ci_upper','ci_lower','hm_coordinate_conversion','hm_code']
dcols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rsid','is_strand_flip','rs_id','N_ctrl','n_bbk','is_diff_AF_gnomAD','n_dataset','inv_var-het_p','direction','N_case','hm_coordinate_conversion','hm_code','variant_id']
comp=str.maketrans('ACGT','TGCA')
def align(a,b):
    # outcome effect allele already aligned to exposure effect allele
    aa=(a.effect_allele.upper(),a.other_allele.upper());bb=(b.effect_allele.upper(),b.other_allele.upper())
    if bb==aa:return 1
    if bb==aa[::-1]:return -1
    ca=(aa[0].translate(comp),aa[1].translate(comp))
    if bb==ca:return 1
    if bb==ca[::-1]:return -1
    return 0
genes=['SLC2A9','ABCG2','SLC22A12','SLC22A11','SLC17A1','PDZK1']
rows=[];seen=set()
for g in genes:
 u=pd.read_csv(f'/app/data/raw/u_{g}_locus.tsv',sep='\t',header=None,names=ucols,dtype={'rsid':str})
 d=pd.read_csv(f'/app/data/raw/g_{g}_locus.tsv',sep='\t',header=None,names=dcols,dtype={'rsid':str})
 u=u.dropna(subset=['rsid']);u['rsid']=u.rsid.str.lower();d=d.dropna(subset=['rsid']);d['rsid']=d.rsid.str.lower()
 # Choose the strongest urate SNP at each locus only if genome-wide significant.
 s=u.sort_values('p_value').iloc[0]; q=d[d.rsid==s.rsid]
 if s.rsid.lower() in seen: print('duplicate locus',g,s.rsid); continue
 if s.p_value>=5e-8 or len(q)==0:print('skip',g,s.rsid,s.p_value,len(q));continue
 q=q.iloc[0];sg=align(s,q)
 if not sg:print('unaligned',g,s.rsid);continue
 # Outcome is log-odds per SD urate. Ratio-ratio is log odds/SD.
 bx=s.beta;by=q.beta*sg;sx=s.standard_error;sy=q.standard_error
 ratio=by/bx;ratio_se=abs(sy/bx);F=(bx/sx)**2
 seen.add(s.rsid.lower())
 rows.append(dict(locus=g,rsid=s.rsid,x=bx,sx=sx,y=by,sy=sy,ratio=ratio,ratio_se=ratio_se,F=F,urate_p=s.p_value,gout_p=q.p_value,eaf=s.effect_allele_frequency))
r=pd.DataFrame(rows);print(r.to_string(index=False,float_format=lambda z:f'{z:.5g}'))
# First-order MR-IVW (weights 1/ratio_se^2), fixed and multiplicative random effects.
w=1/r.ratio_se**2;bivw=np.sum(w*r.ratio)/np.sum(w);se_fixed=math.sqrt(1/w.sum())
Q=np.sum(w*(r.ratio-bivw)**2);df=len(r)-1;Qp=1-stats.chi2.cdf(Q,df);phi=max(1,Q/df);se_rand=se_fixed*math.sqrt(phi)
print('\nIVW fixed beta',bivw,'se',se_fixed,'OR',math.exp(bivw),'CI',math.exp(bivw-1.96*se_fixed),math.exp(bivw+1.96*se_fixed),'p',2*stats.norm.sf(abs(bivw/se_fixed)))
print('Q',Q,'df',df,'p',Qp,'I2',max(0,(Q-df)/Q)*100 if Q>0 else 0,'random se',se_rand,'random p',2*stats.norm.sf(abs(bivw/se_rand)))
# MR-Egger regression on first-order weights: y = intercept + slope*x.
X=np.column_stack([np.ones(len(r)),r.x.values]);wgg=(1/r.sy.values**2)
beta=np.linalg.solve(X.T@(wgg[:,None]*X),X.T@(wgg*r.y.values));res=r.y.values-X@beta
sigma2=np.sum(wgg*res**2)/(len(r)-2);cov=np.linalg.inv(X.T@(wgg[:,None]*X))*sigma2;se=np.sqrt(np.diag(cov))
print('Egger slope',beta[1],'se',se[1],'OR',math.exp(beta[1]),'p',2*stats.t.sf(abs(beta[1]/se[1]),len(r)-2),'intercept',beta[0],'se',se[0],'p',2*stats.t.sf(abs(beta[0]/se[0]),len(r)-2))
# Weighted median of ratios.
o=np.argsort(r.ratio.values);rr=r.ratio.values[o];ww=w.values[o];cw=np.cumsum(ww)/ww.sum();med=rr[np.searchsorted(cw,0.5)];print('weighted median ratio',med,'OR',math.exp(med))
print('\nleave one locus out IVW:')
for i,g in enumerate(r.locus):
 q=r.drop(index=i);wi=1/q.ratio_se**2;bi=np.sum(wi*q.ratio)/wi.sum();sei=math.sqrt(1/wi.sum());print(g,bi,math.exp(bi),2*stats.norm.sf(abs(bi/sei)))
r.to_csv('/app/analysis/tables/transporter_mr_instruments.csv',index=False)
json.dump({'ivw':{'beta':bivw,'se_fixed':se_fixed,'se_random':se_rand,'Q':Q,'Qp':Qp},'egger':{'slope':beta[1],'se':se[1],'intercept':beta[0],'int_se':se[0]}},open('/app/analysis/tables/transporter_mr_summary.json','w'),indent=2)
