"""Two-sample Mendelian randomisation and colocalisation: TYK2 blood expression (eQTLGen, N=31,684) -> psoriasis.
Outcomes: FinnGen R12 L12_PSORIASIS (12,760 cases / 482,181) and GCST90472771 (36,466 cases / 458,078 controls).
All statistics are recomputed here from summary statistics (numpy/scipy only)."""
import pandas as pd, numpy as np, json, sys, os
from scipy import stats
R='/app/data/raw'; T='/app/analysis/tables'
N_EQTL=31684
# ---------- load eQTLGen (blood) TYK2 cis window ----------
eq=pd.read_csv(R+'/eqtlgen/eqtlgen_tyk2_cis.tsv',sep='\t')
eq=eq[eq.GeneSymbol=='TYK2'].copy().set_index('SNP',drop=False)
eq['p']=2*stats.norm.sf(eq.Zscore.abs())
print('eQTLGen TYK2 cis pairs in window: %d ; min p = %.2e (rs%s)'%(len(eq),eq.p.min(),eq.loc[eq.p.idxmin(),'SNP']))
# ---------- load outcomes ----------
cols=['#chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']
fg=pd.read_csv(R+'/finngen/R12_L12_PSORIASIS_chr19_9.3-11.0Mb.tsv',sep='\t',header=None,names=cols,dtype={'rsids':str})
fg['rsids']=fg.rsids.fillna('').astype(str).str.split(',').str[0]
fg=fg[fg.rsids!=''].drop_duplicates('rsids').set_index('rsids')
def load_gcst():
    g=pd.read_csv(R+'/gc/GCST90472771_chr19_region.tsv',sep='\t',dtype={'rsid':str})
    g=g[g.rsid.notna()].drop_duplicates('rsid').set_index('rsid')
    return g
rep=load_gcst() if os.path.exists(R+'/gc/GCST90472771_chr19_region.tsv') and os.path.getsize(R+'/gc/GCST90472771_chr19_region.tsv')>1000 else None
if rep is not None: print('GCST90472771 region variants:',len(rep), list(rep.columns))
# ---------- harmonise eQTL (assessed allele) to FinnGen alt allele ----------
def harmonise(eq, outcome, beta_col, se_col, ref_col='ref', alt_col='alt', af_col='af_alt'):
    d=eq.join(outcome[[ref_col,alt_col,beta_col,se_col,af_col]],how='inner',rsuffix='_o')
    same=d.AssessedAllele==d[alt_col]; flip=d.AssessedAllele==d[ref_col]
    d=d[same|flip].copy()
    d['z_eq']=np.where(same[d.index],d.Zscore,-d.Zscore)
    pal=(d[ref_col]+d[alt_col]).isin(['AT','TA','CG','GC'])
    d['palindromic']=pal.values & (d[af_col]>0.42).values
    d['beta_o']=d[beta_col]; d['se_o']=d[se_col]; d['z_o']=d.beta_o/d.se_o
    return d
H=harmonise(eq,fg,'beta','sebeta')
print('SNPs shared by eQTLGen and FinnGen (alleles resolved): %d ; palindromic ambiguous: %d'%(len(H),H.palindromic.sum()))
Hn=H[~H.palindromic]
# ---------- instruments ----------
def ld_prune(snps, r2_thr=0.1, ldfile=None):
    """prune by LD r2 from 1000G EUR (Ensembl REST, pre-fetched into ldfile dict: rsA -> {rsB: r2})"""
    keep=[]
    for s in snps:
        if all(ldfile.get(a,{}).get(s,0)<r2_thr and ldfile.get(s,{}).get(a,0)<r2_thr for a in keep): keep.append(s)
    return keep
ldfile=json.load(open(R+'/eqtlgen/ld_instruments.json')) if os.path.exists(R+'/eqtlgen/ld_instruments.json') else {}
inst=Hn[Hn.p<5e-8].sort_values('p')
print('cis-eQTLs with p<5e-8: %d'%len(inst))
inst_ids=ld_prune(list(inst.SNP),0.1,ldfile)
I=Hn.loc[inst_ids].copy()
print('independent (r2<0.1) instruments: %d'%len(I))
for rs,r in I.iterrows(): print('   %s  beta_eQTL_z=%+.2f p=%.1e  AF=%.3f  psoriasis OR=%.3f p=%.2e'%(rs,r.z_eq,r.p,r.af_alt,np.exp(r.beta_o),2*stats.norm.sf(abs(r.z_o))))
# ---------- MR ----------
def mr(d):
    bx=d.z_eq; by=d.beta_o; sy=d.se_o
    # exposure 'beta' = eQTL z-score with se = 1 (expression SD units up to a constant), outcome = log OR
    out={}
    out['wald']=(by/bx).values
    out['wald_se']=np.sqrt(sy**2/bx**2 + by**2/bx**4)   # first-order delta method
    w=1/out['wald_se']**2
    out['ivw_fixed']=(w*out['wald']).sum()/w.sum(); out['ivw_fixed_se']=np.sqrt(1/w.sum())
    out['ivw_fixed_p']=2*stats.norm.sf(abs(out['ivw_fixed']/out['ivw_fixed_se']))
    Q=(w*(out['wald']-out['ivw_fixed'])**2).sum(); k=len(d)
    out['Q']=Q; out['Q_p']=stats.chi2.sf(Q,k-1) if k>1 else np.nan
    out['ivw_random_se']=out['ivw_fixed_se']*np.sqrt(max(1,Q/(k-1))) if k>1 else out['ivw_fixed_se']
    out['ivw_random_p']=2*stats.norm.sf(abs(out['ivw_fixed']/out['ivw_random_se']))
    if k>=3:
        # MR-Egger
        A=np.vstack([np.ones(k),bx]).T; W=np.diag(1/sy**2)
        cov=np.linalg.inv(A.T@W@A); b=cov@A.T@W@by
        out['egger_slope']=b[1]; out['egger_slope_se']=np.sqrt(cov[1,1]); out['egger_p']=2*stats.t.sf(abs(b[1]/np.sqrt(cov[1,1])),k-2)
        out['egger_intercept']=b[0]; out['egger_intercept_se']=np.sqrt(cov[0,0]); out['egger_intercept_p']=2*stats.t.sf(abs(b[0]/np.sqrt(cov[0,0])),k-2)
        # weighted median
        o=np.argsort(out['wald']); cw=w[o].cumsum()/w.sum(); out['weighted_median']=out['wald'][o][np.searchsorted(cw,0.5)]
        # weighted mode (simple: weighted mean within ±1 SE of the largest weighted-density point)
        pts=np.linspace(out['wald'].min(),out['wald'].max(),401); dens=np.array([np.sum(w*stats.norm.pdf((p-out['wald'])/out['wald_se'])) for p in pts]); out['weighted_mode']=pts[np.argmax(dens)]
    out['k']=k; out['loo_max']=float(np.max([ (np.delete(w,i)*np.delete(out['wald'],i)).sum()/np.delete(w,i).sum() for i in range(k)])) if k>1 else np.nan
    out['loo_min']=float(np.min([ (np.delete(w,i)*np.delete(out['wald'],i)).sum()/np.delete(w,i).sum() for i in range(k)])) if k>1 else np.nan
    return out
res={'n_instruments':int(len(I))}
if len(I):
    m=mr(I); res['finngen']={k:(float(v) if np.isscalar(v) else [float(x) for x in v]) for k,v in m.items() if k!='wald'}
    print('\nMR (expression z-units -> log OR psoriasis), FinnGen: IVW=%.3f (SE %.3f) p=%.2e; Egger slope=%.3f (p=%.2f), intercept p=%.2f; wmedian=%.3f; wmode=%.3f; Q p=%.2f; LOO range %.3f..%.3f'%(m['ivw_fixed'],m['ivw_fixed_se'],m['ivw_fixed_p'],m.get('egger_slope',np.nan),m.get('egger_p',np.nan),m.get('egger_intercept_p',np.nan),m.get('weighted_median',np.nan),m.get('weighted_mode',np.nan),m['Q_p'],m['loo_min'],m['loo_max']))
    I[['AssessedAllele','OtherAllele','SNPPos','z_eq','p','af_alt','beta_o','se_o']].to_csv(T+'/mr_instruments_harmonised.tsv',sep='\t')
    if rep is not None:
        cols_r=[c for c in rep.columns]
        Hr=harmonise(eq,rep,'beta','standard_error','other_allele','effect_allele','effect_allele_frequency')
        Ir=Hr.loc[[s for s in I.index if s in Hr.index]]
        mr2=mr(Ir); res['gcst90472771']={k:(float(v) if np.isscalar(v) else [float(x) for x in v]) for k,v in mr2.items() if k!='wald'}
        print('MR replication GCST90472771 (k=%d): IVW=%.3f (SE %.3f) p=%.2e; wmedian=%.3f; Egger slope=%.3f p=%.2f'%(len(Ir),mr2['ivw_fixed'],mr2['ivw_fixed_se'],mr2['ivw_fixed_p'],mr2.get('weighted_median',np.nan),mr2.get('egger_slope',np.nan),mr2.get('egger_p',np.nan)))
# ---------- colocalisation (Giambartolomei 2014, implemented from first principles) ----------
def coloc(d, sd1=0.15, sd2=0.2, p1=1e-4, p2=1e-4, p12=1e-5, s=None):
    d=d.dropna(subset=['z_eq','beta_o','se_o','af_alt']).copy()
    d=d[(d.af_alt>0)&(d.af_alt<1)]
    z1=d.z_eq.values; f=d.af_alt.values
    v1=1/(2*f*(1-f)*(N_EQTL+z1**2))          # varbeta for expression (z-based approximation)
    v2=(d.se_o.values)**2
    def abf(v,z,sd):
        w=sd**2; r=v/(v+w); return np.sqrt(r)*np.exp(z**2/2*(1-r))
    a1=abf(v1,z1,sd1); a2=abf(v2,d.z_o.values,sd2)
    a1[a1<1]=1; a2[a2<1]=1
    la1=np.log(a1); la2=np.log(a2); m1=la1.max(); m2=la2.max()
    u=a1*np.exp(-m1); v=a2*np.exp(-m2)
    L1=u.sum()*np.exp(m1); L2=v.sum()*np.exp(m2); L4=(a1*a2).sum()
    L3=np.longdouble(L1)*np.longdouble(L2)-np.longdouble(L4)   # sum_i sum_{j!=i} a1_i a2_j
    L3=max(L3,np.longdouble(1e-300))
    lH=np.array([0.0, np.log(p1)+np.log(1-p2)+np.log(L1), np.log(1-p1)+np.log(p2)+np.log(L2), np.log(p1)+np.log(p2)+np.log(float(L3)), np.log(p12)+np.log(L4)])
    pp=np.exp(lH-lH.max()); pp/=pp.sum()
    return {'PP.H0':pp[0],'PP.H1':pp[1],'PP.H2':pp[2],'PP.H3':pp[3],'PP.H4':pp[4],'n_snps':int(len(d)),'max_log_abf_eqtl':float(la1.max()),'max_log_abf_gwas':float(la2.max())}
win=Hn[(Hn.SNPPos>=10380676-1000000)&(Hn.SNPPos<=10380676+1000000)]
# eQTLGen positions are GRCh37; TYK2 TSS GRCh37 = 10,386,703 -> use +/-1Mb around gene centre from the file (GenePos)
c=eq.GenePos.iloc[0]; win=Hn[(Hn.SNPPos>=c-1000000)&(Hn.SNPPos<=c+1000000)]
print('\nColocalisation window: %d SNPs with both eQTL and GWAS statistics (TYK2 centre GRCh37 %d +/- 1Mb)'%(len(win),c))
cs=default=dict(sens=[])
for sd1,sd2 in [(0.15,0.2),(0.1,0.2),(0.3,0.2),(0.15,0.1),(0.15,0.3)]:
    r=coloc(win,sd1,sd2); print('  coloc sd1=%.2f sd2=%.2f: '%(sd1,sd2), {k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()})
    cs['sens'].append(dict(sd1=sd1,sd2=sd2,**r))
res['coloc']=cs
# negative-control colocalisation: random 2-Mb windows elsewhere on chr19? use the same eQTL Z for other genes -> skip; instead permute outcome betas
rng=np.random.default_rng(1); perm=[coloc(win.assign(beta_o=rng.permutation(win.beta_o.values),se_o=win.se_o.values))['PP.H4'] for _ in range(20)]
print('  permutation control (GWAS betas shuffled within window): PP.H4 max over 20 permutations = %.3f'%max(perm))
res['coloc']['perm_control_maxPPH4']=float(max(perm))
json.dump(res,open(T+'/mr_coloc_results.json','w'),indent=1)
print('\nDirection check: Spearman rho between eQTL z and GWAS z across all shared SNPs with eQTL p<1e-3:', stats.spearmanr(Hn[Hn.p<1e-3].z_eq, Hn[Hn.p<1e-3].z_o))
