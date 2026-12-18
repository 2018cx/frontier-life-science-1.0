import json, pysam, pandas as pd, numpy as np, math
from scipy.stats import norm
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90480001-GCST90481000/GCST90480249/harmonised/GCST90480249.h.tsv.gz'
# fetch NOS2 +/- 50kb GWAS region
hits=[]
with pysam.TabixFile(url) as t:
 for r in t.fetch('17',27706765,27850528,parser=pysam.asTuple()):
  # cols: chrom pos EA OA OR SE AF P rsid ciup,cildown,alt,ncase...
  hits.append((r[1],r[2],r[3],r[4],r[5],r[6],r[7],r[8]))
g=pd.DataFrame(hits,columns=['pos','EA','OA','OR','SE','AF','P','rsid'])
for c in ['pos','OR','SE','AF','P']: g[c]=pd.to_numeric(g[c],errors='coerce')
g['beta_asthma']=np.log(g.OR)
print('GWAS region rows',len(g),'unique rsids',g.rsid.nunique(),'min P',g.loc[g.P.idxmin(),['rsid','pos','EA','OA','OR','SE','P']].to_dict())
top=g.loc[g.P.idxmin()]
print('Genome-wide significant (P<5e-8) rows',int((g.P<5e-8).sum()))
for th in [1e-5,1e-4,1e-3]: print('P<',th,int((g.P<th).sum()))

e=pd.DataFrame(json.load(open('/app/analysis/gtex_nos2_lung.json'))['data'])
e['ref']=e.variantId.str.extract(r'^chr\d+_\d+_([^_]+)_[^_]+_b38$')
e['alt']=e.variantId.str.extract(r'^chr\d+_\d+_[^_]+_([^_]+)_b38$')
m=e.merge(g,left_on='snpId',right_on='rsid',how='left',suffixes=('_eqtl','_gwas'))
m['alleles_match']=((m.EA==m.alt)&(m.OA==m.ref))|((m.EA==m.ref)&(m.OA==m.alt))
m=m[m.alleles_match & m.beta_asthma.notna()].copy()
m['gwas_beta_alt']=np.where(m.EA==m.alt,m.beta_asthma,-m.beta_asthma)
m['gwas_se']=m.gwas_beta_alt.abs()/norm.isf(m.P/2)
# Note SE applies to beta regardless sign allele
m['wald_ratio_per_expr_SD']=m.gwas_beta_alt/m.nes
m['wald_p']=m.P
# top cis eQTL by GTEx p
m=m.sort_values('pValue')
print('\nMatched lung cis-eQTL/GWAS variants:')
cols=['snpId','pos_eqtl','ref','alt','nes','pValue','EA','OR','P','gwas_beta_alt','wald_ratio_per_expr_SD','wald_p']
print(m[cols].to_string(index=False,float_format=lambda x:f'{x:.4g}'))
# Most significant asthma variant weighted by evidence; use most significant eQTL for MR instrument
r=m.iloc[0]
z=norm.isf(r.pValue/2); F=z*z
mr_se=abs(r.gwas_se/r.nes)
mr_ci=(r.wald_ratio_per_expr_SD-1.96*mr_se,r.wald_ratio_per_expr_SD+1.96*mr_se)
print('MR 95% CI (log scale)',mr_ci)
print(f'\nTop eQTL instrument {r.snpId}: expression Z={z:.3f}, F={F:.2f}; MR log-OR/expression SD={r.wald_ratio_per_expr_SD:.4f}, delta SE using GWAS SE only={mr_se:.4f}, Wald p={r.wald_p:.4g}')
# combine variants as correlated sensitivity: median and sign concordance
print('eQTL variants jointly lower/upper asthma:',int((m.gwas_beta_alt*m.nes>0).sum()),'/',len(m),'same sign')
# Output data
m.to_csv('/app/analysis/genetic_nos2_asthma_results.tsv',sep='\t',index=False)
