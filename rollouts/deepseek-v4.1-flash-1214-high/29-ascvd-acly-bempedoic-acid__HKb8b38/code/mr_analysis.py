import pandas as pd,numpy as np,json
from scipy.stats import norm,chi2
E=pd.read_csv('/app/analysis/eqtlgen_ACLY.tsv',sep='\t')
cl=json.load(open('/app/analysis/acly_1000g_clumped.json'))
ids=[s for s,p,pos in cl if p<5e-8]
L=pandas if False else None
LD=pd.read_csv('/app/analysis/acly_1000g_eur_ld.tsv.gz',sep='\t',index_col=0)
alleles=json.load(open('/app/analysis/acly_1000g_alleles.json'))
comp=str.maketrans('ACGT','TGCA')
def orientation(eqt, eqtother, ref, alt):
 # return coefficient mapping outcome-beta-for-alt to beta-for-egt allele
 def match(a,b): return a==b or a==b.translate(comp)
 if eqt==alt: return 1.0
 if eqt==ref: return -1.0
 # ambiguous complement cases are excluded
 return None
rows=[]
for s in ids:
 e=E[E.SNP==s].iloc[0]; N=float(e.NrSamples); be=float(e.Zscore)/np.sqrt(N); ae=str(e.AssessedAllele); ao=str(e.OtherAllele)
 row={'rsid':s,'pos37':int(e.SNPPos),'e_allele':ae,'e_other':ao,'N_expr':N,'Z_expr':float(e.Zscore),'p_expr':float(e.Pvalue),'beta_expr_sd':be,'se_expr_sd':1/np.sqrt(N)}
 # 1000G orientation of LD dosage (VCF alt)
 vref,valt=alleles[s]; row['ld_sign_assessed']=1.0 if ae==valt else (-1.0 if ae==vref else None)
 rows.append(row)
H=pd.DataFrame(rows)
# LD matrix oriented to exposure allele
R=LD.loc[ids,ids].values.copy()
for a in range(len(ids)):
 for b in range(len(ids)):
  R[a,b]*=H.ld_sign_assessed.iloc[a]*H.ld_sign_assessed.iloc[b]
H['r12']=[R[i,j] for i,j in [(0,1),(0,2),(1,2)][:3]] if False else 0
# reported pairwise for n=3
pairs={f'{ids[i]}-{ids[j]}':float(R[i,j]) for i in range(len(ids)) for j in range(i+1,len(ids))}
# outcomes
G=pd.read_csv('/app/analysis/acly_glgc_ldl.tsv',sep='\t')
F1=pd.read_csv('/app/analysis/acly_finngen_I9_CHD.tsv',sep='\t')
F2=pd.read_csv('/app/analysis/acly_finngen_I9_MI_STRICT.tsv',sep='\t')
outdefs=[('LDL_mg_dL',G,'alt','ref','beta','se'),('FinnGen_CHD',F1,'alt','ref','beta','sebeta'),('FinnGen_strict_MI',F2,'alt','ref','beta','sebeta')]
res={'instruments':H.to_dict('records'),'pairwise_LD_r':pairs,'outcomes':{}}
def ivw_corr(x,y,se,R):
 V=np.diag(se)@R@np.diag(se); Vi=np.linalg.inv(V); den=x@Vi@x; b=(x@Vi@y)/den; se_b=np.sqrt(1/den); q=float((y-b*x)@Vi@(y-b*x)); return float(b),float(se_b),float(q)
def weighted_median(r,w):
 ix=np.argsort(r); r=r[ix];w=w[ix];cw=np.cumsum(w)/sum(w)
 k=np.where(cw>=.5)[0][0]
 # lower weighted median convention: take mean r[k] if exact .5, else r[k]
 return float(r[k])
for name,df,ac,rc,bc,sc in outdefs:
 ys=[]; ss=[]; matched=[]; wr=[]; keep=[]
 for i,h in H.iterrows():
  o=df[df.rsid==h.rsid] if 'rsid' in df else df[df.rsids==h.rsid]
  if len(o)==0:
   continue
  o=o.iloc[0]; sg=orientation(h.e_allele,h.e_other,o[rc],o[ac]);
  if sg is None: raise RuntimeError(('ambiguous',h.rsid,o[rc],o[ac],h.e_allele))
  y=sg*float(o[bc]); sy=float(o[sc]); ys.append(y);ss.append(sy);matched.append(sg);keep.append(i)
  ratio=y/h.beta_expr_sd; ratio_se=sy/abs(h.beta_expr_sd); wr.append({'rsid':h.rsid,'beta_outcome':y,'se_outcome':sy,'beta_per_sd_expr':ratio,'se_ratio':ratio_se,'Wald_Z':ratio/ratio_se})
 x=H.beta_expr_sd.values[keep];y=np.array(ys);se=np.array(ss);RR=R[np.ix_(keep,keep)];b,seb,q=ivw_corr(x,y,se,RR);p=2*norm.sf(abs(b/seb))
 # diagonal IVW and pluripotential sensitivity
 w=1/se**2; b_i=np.sum(w*x*y)/np.sum(w*x*x); se_i=np.sqrt(1/np.sum(w*x*x)); q_i=np.sum((y-b_i*x)**2/se**2)
 ratios=y/x; rw=abs(x/se); bmed=weighted_median(ratios,rw) if len(x)>=3 else None
 # MR-Egger unweighted correlation matrix omitted; diagonal approximate weighted regression includes intercept
 egger=None
 if len(x)>=3:
  X=np.column_stack([np.ones(len(x)),x]); W=np.diag(1/(se**2)*abs(x)) # diagonal MR-Egger sensitivity
  coef=np.linalg.solve(X.T@W@X,X.T@W@y); resid=y-X@coef; sigma2=float(resid.T@W@resid/(len(x)-2)); cov=sigma2*np.linalg.inv(X.T@W@X); egger={'slope':float(coef[1]),'slope_se':float(np.sqrt(cov[1,1])),'intercept':float(coef[0]),'intercept_se':float(np.sqrt(cov[0,0]))}
 # leave one out correlated IVW
 loo=[]
 for k in range(len(x)):
  ix=[j for j in range(len(x)) if j!=k]; bb,sss,qq=ivw_corr(x[ix],y[ix],se[ix],RR[np.ix_(ix,ix)]);loo.append({'omit':ids[keep[k]],'beta':bb,'se':sss})
 res['outcomes'][name]={'matched_signs':matched,'per_variant':wr,'correlated_IVW':{'beta_per_1SD_expression':b,'se':seb,'CI95':[b-1.96*seb,b+1.96*seb],'P':float(p),'Q_corr':q,'Q_df':len(x)-1,'Q_p':float(chi2.sf(q,len(x)-1))},'iid_IVW_sensitivity':{'beta':float(b_i),'se':float(se_i),'Q':float(q_i)},'weighted_median_sensitivity':bmed,'MR_Egger_sensitivity':egger,'leave_one_out_corr_IVW':loo}
json.dump(res,open('/app/analysis/mr_results.json','w'),indent=2)
print(json.dumps(res,indent=2))
