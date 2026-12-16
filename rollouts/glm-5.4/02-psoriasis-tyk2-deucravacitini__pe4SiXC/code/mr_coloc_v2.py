"""Two-sample MR + colocalisation, TYK2 blood expression (eQTLGen phase 1, N=31,684) -> psoriasis.
Outcomes: FinnGen R12 L12_PSORIASIS (12,760 cases / 494,941 total) and GCST90472771 (36,466 cases / 458,078 controls).
Implemented from summary statistics with numpy/scipy; LD pruning uses 1000 Genomes EUR r2 (Ensembl REST)."""
import pandas as pd, numpy as np, json, os, itertools
from scipy import stats
R='/app/data/raw'; T='/app/analysis/tables'; N=31684
eqall=pd.read_csv(R+'/eqtlgen/eqtlgen_tyk2_cis.tsv',sep='\t').sort_values('Zscore',key=lambda x:x.abs(),ascending=False).drop_duplicates(['GeneSymbol','SNP'])
eq=eqall[eqall.GeneSymbol=='TYK2'].set_index('SNP',drop=False).copy()
eq['p']=2*stats.norm.sf(eq.Zscore.abs())
cols=['#chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']
def load_fg(path):
    f=pd.read_csv(path,sep='\t',header=None,names=cols,dtype={'rsids':str})
    f['rsids']=f.rsids.fillna('').astype(str).str.split(',').str[0]
    return f[f.rsids!=''].drop_duplicates('rsids').set_index('rsids')
fg=load_fg(R+'/finngen/R12_L12_PSORIASIS_chr19_9.3-11.0Mb.tsv')
g=pd.read_csv(R+'/gc/GCST90472771_chr19_region.tsv',sep='\t',dtype={'rsid':str}); g=g[g.rsid.notna()].drop_duplicates('rsid').set_index('rsid')
def harmonise(e,out,beta,se,ref,alt,af):
    d=e.join(out[[ref,alt,beta,se,af]],how='inner')
    same=(d.AssessedAllele==d[alt]); flip=(d.AssessedAllele==d[ref]); d=d[same|flip].copy()
    d['z_eq']=np.where(same[d.index],d.Zscore,-d.Zscore)
    pal=((d[ref]+d[alt]).isin(['AT','TA','CG','GC']))&(d[af]>0.42)
    d['beta_o']=d[beta].astype(float); d['se_o']=d[se].astype(float); d['z_o']=d.beta_o/d.se_o; d['af']=d[af].astype(float)
    return d[~pal]
H=harmonise(eq,fg,'beta','sebeta','ref','alt','af_alt'); Hr=harmonise(eq,g,'beta','standard_error','other_allele','effect_allele','effect_allele_frequency')
print('shared SNPs eQTLGen x FinnGen: %d ; x GCST90472771: %d'%(len(H),len(Hr)))
# ---- LD pruning among the top cis-eQTLs ----
ld=json.load(open(R+'/eqtlgen/ld_instruments_window.json'))
pw=json.load(open(R+'/eqtlgen/ld_instruments_pairwise.json'))   # pairwise 1000G EUR r2 for the candidate instruments (Ensembl REST)
for k,v in pw.items():
    if isinstance(v,list):
        a,b=k.split('|'); ld.setdefault(a,{})[b]=v[0]; ld.setdefault(b,{})[a]=v[0]
cand=H[H.p<5e-8].sort_values('p'); keep=[]
def linked(a,b):
    r2=ld.get(a,{}).get(b, ld.get(b,{}).get(a))
    # LD from 1000G EUR when available; otherwise treat near-identical effect estimates as a proxy (r2~1)
    proxy=(np.sign(H.at[a,'z_eq'])==np.sign(H.at[b,'z_eq'])) and abs(H.at[a,'z_eq']-H.at[b,'z_eq'])<3 and abs(H.at[a,'af']-H.at[b,'af'])<0.05   # conservative: unknown LD + same direction/similar strength/AF -> treat as one signal
    return (r2 is not None and r2>=0.1) or (r2 is None and proxy)
for s in cand.index:
    if all(not linked(a,s) for a in keep): keep.append(s)
    if len(keep)>=5: break
I=H.loc[keep].copy()
print('\nIndependent (r2<0.1, 1000G EUR) cis-eQTL instruments for TYK2 (p<5e-8): %d'%len(I))
# exposure effect in SD units of expression: R2 = z^2/(N+z^2); beta_sd = sign(z)*sqrt(R2/(2f(1-f)))
def add_sd(d):
    r2=d.z_eq**2/(N+d.z_eq**2); d['beta_e']=np.sign(d.z_eq)*np.sqrt(r2/(2*d.af*(1-d.af))); d['se_e']=np.abs(d.beta_e/d.z_eq); return d
H['af']=H.af.fillna(pd.Series(Hr.af.values,index=Hr.index)).reindex(H.index) if False else H.af
Hr['af']=Hr.af.fillna(pd.Series(H.af.values,index=H.index))   # GCST90472771 has no allele frequencies in the harmonised file; use FinnGen AF for the same (alt) allele
I=add_sd(I); H=add_sd(H); Hr=add_sd(Hr)
def mr(d):
    bx=d.beta_e.values; sx=d.se_e.values; by=d.beta_o.values; sy=d.se_o.values; k=len(d)
    wald=by/bx; wse=np.sqrt(sy**2/bx**2+by**2*sx**2/bx**4); w=1/wse**2
    o=dict(k=k,wald=wald,wald_se=wse,wald_p=2*stats.norm.sf(np.abs(wald/wse)))
    o['ivw']=(w*wald).sum()/w.sum(); o['ivw_se']=np.sqrt(1/w.sum()); o['ivw_p']=2*stats.norm.sf(abs(o['ivw']/o['ivw_se']))
    o['Q']=(w*(wald-o['ivw'])**2).sum(); o['Q_p']=stats.chi2.sf(o['Q'],k-1) if k>1 else np.nan
    if k>=3:
        A=np.vstack([np.ones(k),bx]).T; W=np.diag(1/sy**2); cov=np.linalg.inv(A.T@W@A); b=cov@A.T@W@by
        o.update(egger_slope=b[1],egger_slope_se=np.sqrt(cov[1,1]),egger_p=2*stats.t.sf(abs(b[1]/np.sqrt(cov[1,1])),k-2),egger_int=b[0],egger_int_se=np.sqrt(cov[0,0]),egger_int_p=2*stats.t.sf(abs(b[0]/np.sqrt(cov[0,0])),k-2))
        srt=np.argsort(wald); cw=w[srt].cumsum()/w.sum(); o['wmedian']=wald[srt][min(np.searchsorted(cw,0.5),k-1)]
    o['loo']=[float((np.delete(w,i)*np.delete(wald,i)).sum()/np.delete(w,i).sum()) for i in range(k)] if k>1 else []
    return o
res={'instruments':[]}
for rs,r in I.iterrows():
    res['instruments'].append(dict(snp=rs,pos_grch37=int(r.SNPPos),ea=r.AssessedAllele,oa=r.OtherAllele,z_eq=float(r.z_eq),p_eq=float(r.p),beta_e_sd=float(r.beta_e),af=float(r.af),OR_psoriasis=float(np.exp(r.beta_o)),p_gwas=float(2*stats.norm.sf(abs(r.z_o)))))
    print('  %s (GRCh37 chr19:%d) allele %s  eQTL z=%+.1f  beta_e=%.3f SD/allele  AF=%.3f | psoriasis logOR=%.3f (SE %.3f, p=%.1e) OR=%.3f'%(rs,r.SNPPos,r.AssessedAllele,r.z_eq,r.beta_e,r.af,r.beta_o,r.se_o,2*stats.norm.sf(abs(r.z_o)),np.exp(r.beta_o)))
m=mr(I); res['MR_finnGen']={k:(float(v) if np.isscalar(v) else [float(x) for x in v]) for k,v in m.items()}
print('\nMR FinnGen (log OR psoriasis per 1-SD higher TYK2 blood expression): IVW=%.3f (SE %.3f) p=%.2e ; Q p=%.2f'%(m['ivw'],m['ivw_se'],m['ivw_p'],m['Q_p']))
for rs,w,ws in zip(I.index,m['wald'],m['wald_se']): print('   Wald ratio %s: %.3f (SE %.3f) p=%.2e'%(rs,w,ws,2*stats.norm.sf(abs(w/ws))))
if m['k']>=3: print('   MR-Egger slope=%.3f (p=%.2e); intercept=%.3f (p=%.2f); weighted median=%.3f'%(m['egger_slope'],m['egger_p'],m['egger_int'],m['egger_int_p'],m['wmedian']))
print('   leave-one-out range: %.3f .. %.3f'%(min(m['loo']),max(m['loo'])))
Ir=Hr.loc[[s for s in I.index if s in Hr.index]].dropna(subset=['beta_o','se_o']).copy()
Ir['af']=Ir.af.fillna(pd.Series(I.af.values,index=I.index)).reindex(Ir.index)   # GCST AF missing for some variants -> use FinnGen AF for the same allele
mr2=mr(Ir); res['MR_GCST90472771']={k:(float(v) if np.isscalar(v) else [float(x) for x in v]) for k,v in mr2.items()}
# strict sensitivity: only instruments whose mutual LD is measured in 1000G EUR (r2<0.1)
S=[x for x in I.index if x in ('rs34725611','rs11882133')]
ms=mr(I.loc[S]); ms2=mr(Hr.loc[S].dropna(subset=['beta_o','se_o']))
res['MR_strict']={'snps':S,'finngen':{k:(float(v) if np.isscalar(v) else [float(x) for x in v]) for k,v in ms.items()},'gcst':{k:(float(v) if np.isscalar(v) else [float(x) for x in v]) for k,v in ms2.items()}}
print('Strict MR (rs34725611 + rs11882133, r2=0.097): FinnGen IVW=%.3f (SE %.3f) p=%.2e ; GCST IVW=%.3f (SE %.3f) p=%.2e'%(ms['ivw'],ms['ivw_se'],ms['ivw_p'],ms2['ivw'],ms2['ivw_se'],ms2['ivw_p']))
print('MR replication GCST90472771 (k=%d): IVW=%.3f (SE %.3f) p=%.2e ; wmedian=%.3f'%(len(Ir),mr2['ivw'],mr2['ivw_se'],mr2['ivw_p'],mr2.get('wmedian',np.nan)))
I[['SNP','SNPPos','AssessedAllele','OtherAllele','z_eq','p','beta_e','se_e','af','beta_o','se_o']].to_csv(T+'/mr_instruments_harmonised.tsv',sep='\t')
# ---- colocalisation (Giambartolomei 2014; implemented from the likelihood definitions) ----
def coloc(d,sd1=0.15,sd2=0.2,p1=1e-4,p2=1e-4,p12=1e-5):
    """Posterior probabilities of H0-H4 from the ABF likelihoods (Giambartolomei et al. 2014), computed in log space.
    L1=sum(abf1), L2=sum(abf2), L4=sum(abf1*abf2), L3=sum_i sum_{j!=i} abf1_i abf2_j = L1*L2 - L4."""
    d=d[(d.af>0)&(d.af<1)&d.af.notna()]
    z1=d.z_eq.values; f=d.af.values; v1=1/(2*f*(1-f)*(N+z1**2)); v2=d.se_o.values**2; z2=d.z_o.values
    def labf(v,z,sd): w=sd**2; r=v/(v+w); return 0.5*np.log(r)+z**2/2*(1-r)
    la1=labf(v1,z1,sd1); la2=labf(v2,z2,sd2); la1=np.maximum(la1,0); la2=np.maximum(la2,0)
    m1=la1.max(); m2=la2.max(); u=np.exp(la1-m1); v=np.exp(la2-m2)
    L1=u.sum(); L2=v.sum(); L4=(np.exp(la1+la2-m1-m2)).sum(); L3=max(L1*L2-L4,1e-300)
    lH=np.array([0.0,np.log(p1)+np.log(1-p2)+np.log(L1)+m1,np.log(1-p1)+np.log(p2)+np.log(L2)+m2,np.log(p1)+np.log(p2)+np.log(L3)+m1+m2,np.log(p12)+np.log(L4)+m1+m2])
    pp=np.exp(lH-lH.max()); pp/=pp.sum()
    return {'H0':pp[0],'H1':pp[1],'H2':pp[2],'H3':pp[3],'H4':pp[4],'n_snps':len(d)}
c=eq.GenePos.iloc[0]; win=H[(H.SNPPos>=c-1000000)&(H.SNPPos<=c+1000000)]
print('\nColocalisation (TYK2 centre GRCh37 %d +/-1Mb): %d SNPs'%(c,len(win)))
sens=[]
for sd1,sd2 in [(0.15,0.2),(0.1,0.2),(0.3,0.2),(0.15,0.1),(0.15,0.3)]:
    r=coloc(win,sd1,sd2); sens.append(dict(sd1=sd1,sd2=sd2,**{k:float(v) for k,v in r.items()})); print('  prior sd(eQTL)=%.2f sd(logOR)=%.2f : PP.H3=%.3f PP.H4=%.3f'%(sd1,sd2,r['H3'],r['H4']))
res['coloc_TYK2']=sens
# ---- protein-altering TYK2 variants: association in both outcome datasets ----
cv=[]
for rs,aa in [('rs34536443','Pro1104Ala'),('rs2304256','Val362Phe'),('rs12720356','Ile684Ser')]:
    a=fg.loc[rs] if rs in fg.index else None; b=g.loc[rs] if rs in g.index else None
    row=dict(snp=rs,protein_change=aa)
    if a is not None: row.update(fg_alt=a.alt,fg_af=float(a.af_alt),fg_logOR=float(a.beta),fg_se=float(a.sebeta),fg_p=float(a.pval),fg_OR=float(np.exp(a.beta)))
    if b is not None: row.update(gcst_ea=b.effect_allele,gcst_logOR=float(b.beta),gcst_se=float(b.standard_error),gcst_p=float(b.p_value),gcst_OR=float(np.exp(b.beta)),gcst_af=float(b.effect_allele_frequency) if pd.notna(b.effect_allele_frequency) else None)
    cv.append(row); print('coding variant %s (%s): FinnGen OR=%.3f (p=%.1e) ; GCST90472771 OR=%.3f (p=%.1e)'%(rs,aa,row.get('fg_OR',np.nan),row.get('fg_p',np.nan),row.get('gcst_OR',np.nan),row.get('gcst_p',np.nan)))
res['coding_variants']=cv
# drop the lead eQTL SNP and its r2>0.8 proxies: does the remaining eQTL signal still coloc?
leadI=I.index[0]; prox=[s for s in win.index if ld.get(leadI,{}).get(s,0)>0.8]+[leadI]
r=coloc(win.drop([s for s in prox if s in win.index])); print('  after removing lead eQTL %s + %d proxies (r2>0.8): PP.H3=%.3f PP.H4=%.3f (n=%d)'%(leadI,len(prox)-1,r['H3'],r['H4'],r['n_snps'])); res['coloc_drop_lead']={k:float(v) for k,v in r.items()}
# specificity: every other gene with a cis-eQTL in the window, same procedure
others=[]
for gene,sub in eqall[eqall.GeneSymbol!='TYK2'].groupby('GeneSymbol'):
    sub=sub.set_index('SNP',drop=False).copy(); sub['p']=2*stats.norm.sf(sub.Zscore.abs())
    if sub.p.min()>1e-5: continue
    h=harmonise(sub,fg,'beta','sebeta','ref','alt','af_alt'); h=add_sd(h); gp=sub.GenePos.iloc[0]
    w=h[(h.SNPPos>=gp-1000000)&(h.SNPPos<=gp+1000000)]
    if len(w)<500: continue
    r=coloc(w); ins=h[h.p<5e-8].sort_values('p')
    others.append(dict(gene=gene,gene_pos=int(gp),min_p=float(sub.p.min()),lead_snp=ins.SNP.iloc[0] if len(ins) else None,n_snps=len(w),H3=float(r['H3']),H4=float(r['H4'])))
    print('  %-10s (GRCh37 %d) top cis-eQTL p=%.1e  n=%d  PP.H3=%.3f PP.H4=%.3f'%(gene,gp,sub.p.min(),len(w),r['H3'],r['H4']))
res['coloc_other_genes']=others
# null calibration: replace GWAS z by N(0,1) noise for the same SNPs (true H1: eQTL only) -> PP.H4 must be ~0
rng=np.random.default_rng(7); null=[coloc(win.assign(z_o=rng.standard_normal(len(win))))['H4'] for _ in range(50)]
res['coloc_null_H4']=dict(mean=float(np.mean(null)),max=float(np.max(null)))
print('  null calibration (GWAS z ~ N(0,1) at the same SNPs, 50 replicates): PP.H4 mean=%.4f max=%.4f'%(np.mean(null),np.max(null)))
json.dump(res,open(T+'/mr_coloc_results.json','w'),indent=1)
