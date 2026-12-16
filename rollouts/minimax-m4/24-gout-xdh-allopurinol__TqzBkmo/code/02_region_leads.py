import pandas as pd, numpy as np
T='/app/analysis/tables'
XDH_START, XDH_END = 31334320, 31414756

ur=pd.read_csv(f'{T}/region_panukbb_urate_chr2_31-32Mb.tsv', sep='\t')
ur['pos']=ur['pos'].astype(int)
ur['p']=10**(-ur['neglog10_pval_meta'].astype(float))
ur['beta']=ur['beta_meta'].astype(float); ur['se']=ur['se_meta'].astype(float)
ur=ur.dropna(subset=['p','beta','se'])
print('=== Pan-UKBB urate (meta, n=420,090; IRNT SD units) ===')
print('variants in 1 Mb window:', len(ur))
sig=ur[ur['p']<5e-8]
print('variants with p<5e-8:', len(sig), ' min p = %.3g'%ur['p'].min())
lead=ur.loc[ur['p'].idxmin()]
print('LEAD: chr2:%d %s>%s  beta=%.4f se=%.4f  p=%.3g  af=%.3f  inXDH=%s'%(
    lead['pos'], lead['ref'], lead['alt'], lead['beta'], lead['se'], lead['p'], float(lead['af_meta']),
    XDH_START<=lead['pos']<=XDH_END))
print('EUR-specific: beta_EUR=%s se_EUR=%s neglog10p_EUR=%s'%(lead['beta_EUR'],lead['se_EUR'],lead['neglog10_pval_EUR']))
top=ur.nsmallest(12,'p')[['pos','ref','alt','af_meta','beta','se','p','neglog10_pval_heterogeneity']]
print(top.to_string(index=False))
# how many genome-wide-significant variants sit inside XDH
inside=sig[(sig.pos>=XDH_START)&(sig.pos<=XDH_END)]
print('significant variants inside XDH gene body:', len(inside))
if len(inside): print(inside[['pos','ref','alt','beta','se','p']].to_string(index=False))

for name in ['finngen_M13_GOUT','finngen_GOUT_STRICT','finngen_GOUT_NOS']:
    g=pd.read_csv(f'{T}/region_{name}_chr2_31-32Mb.tsv', sep='\t')
    g['pos']=g['pos'].astype(int)
    for c in ['pval','beta','sebeta','af_alt']: g[c]=pd.to_numeric(g[c], errors='coerce')
    g=g.dropna(subset=['pval','beta','sebeta'])
    print(f'=== {name} ===  variants {len(g)}  min p = {g["pval"].min():.3g}')
    l=g.loc[g['pval'].idxmin()]
    print('  LEAD: chr2:%d %s>%s rsid=%s gene=%s beta=%.4f se=%.4f p=%.3g af=%.3f'%(
        l['pos'], l['ref'], l['alt'], l['rsids'], l['nearest_genes'], l['beta'], l['sebeta'], l['pval'], float(l['af_alt'])))
    print(g.nsmallest(6,'pval')[['pos','ref','alt','rsids','nearest_genes','beta','sebeta','pval','af_alt']].to_string(index=False))

# GTEx eQTL overlap with the urate lead
eq=pd.read_csv(f'{T}/gtex_v8_XDH_significant_eqtl.tsv', sep='\t')
eq['pos']=eq['variantId'].str.split('_').str[1].astype(int)
print('=== GTEx v8 XDH eQTLs (significant) ===  n =', len(eq), ' tissues =', eq['tissueSiteDetailId'].nunique())
print('eQTL variants within XDH body:', ((eq.pos>=XDH_START)&(eq.pos<=XDH_END)).sum())
hit=eq[eq.pos==int(lead['pos'])]
print('urate lead variant present among GTEx XDH eQTLs:', len(hit))
if len(hit): print(hit[['tissueSiteDetailId','variantId','pValue','nes']].to_string(index=False))
