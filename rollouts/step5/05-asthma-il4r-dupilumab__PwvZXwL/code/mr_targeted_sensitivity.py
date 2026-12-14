import json,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm,chi2

REG=Path('/app/analysis/gwas_regions')
OUT=Path('/app/analysis')


def load(source):
    d=pd.read_csv(REG/f'{source}.region.tsv',sep='\t')
    d['rsid']=d['rs_id'].fillna(d['rsid']) if 'rs_id' in d else d['rsid']
    if 'odds_ratio' in d:
        d['beta']=np.log(d.odds_ratio)
        d['se']=(np.log(d.ci_upper)-np.log(d.ci_lower))/(2*1.959963984540054)
        d['se']=d['standard_error'].fillna(d['se'])
    else:
        d['beta']=d.beta;d['se']=d.standard_error
    return d


def merge_harmonize(exp,out):
    m=exp.merge(out,on='rsid',suffixes=('_e','_o'))
    same=(m.effect_allele_e==m.effect_allele_o)&(m.other_allele_e==m.other_allele_o)
    swap=(m.effect_allele_e==m.other_allele_o)&(m.other_allele_e==m.effect_allele_o)
    m=m[same|swap].copy()
    m['bo']=m.beta_o*np.where(swap.loc[m.index],-1,1)
    m['so']=m.se_o
    return m


def ivw(m):
    ratio=m.bo/m.beta_e
    var=(m.so/m.beta_e.abs())**2+(m.bo*m.se_e/m.beta_e**2)**2
    w=1/var
    b=float(np.sum(w*ratio)/np.sum(w));se=float(np.sqrt(1/np.sum(w)))
    q=float(np.sum(w*(ratio-b)**2));df=len(m)-1
    tau=max(0,(q-df)/(w.sum()-(w**2).sum()/w.sum())) if df>0 else 0
    wr=1/(var+tau);br=float(np.sum(wr*ratio)/wr.sum());ser=float(np.sqrt(1/wr.sum()))
    return {'n':len(m),'beta_fixed':b,'se_fixed':se,'p_fixed':float(2*norm.sf(abs(b/se))),
            'OR':float(np.exp(b)),'beta_random':br,'se_random':ser,'p_random':float(2*norm.sf(abs(br/ser))),
            'Q':q,'Q_df':df,'Q_p':float(chi2.sf(q,df)) if df else None,'I2':float(max(0,(q-df)/q)) if q else 0,
            'min_F':float(((m.beta_e/m.se_e)**2).min())}

instruments=pd.read_csv('/app/analysis/mr_instruments.tsv',sep='\t')
summaries={s:load(s) for s in ['GCST90469598','GCST90179336','GCST90652530','GCST90476024']}
rows=[]
for exposure in ['GCST90469598','GCST90179336']:
    x=instruments[instruments.exposure==exposure]
    subsets={
        'single_strongest_pqtl':x.nsmallest(1,'p_value'),
        'pqtl_p_lt_1e-10':x[x.p_value<1e-10],
        'pqtl_p_lt_1e-10_and_MAF_ge_0.05':x[(x.p_value<1e-10)&(x.eaf>=0.05)],
        'all_ld_clumped_pqtl_MAF_ge_0.05':x[x.eaf>=0.05],
    }
    for subset_name,subset in subsets.items():
        for outcome in ['GCST90652530','GCST90476024']:
            m=merge_harmonize(subset,summaries[outcome])
            if m.empty:continue
            result=ivw(m);result.update({'exposure':exposure,'outcome':outcome,'subset':subset_name,
                                          'instrument_rsids':','.join(m.rsid.astype(str))})
            rows.append(result)
out=pd.DataFrame(rows)
out.to_csv(OUT/'mr_targeted_sensitivity.tsv',sep='\t',index=False)
print(out.to_string(index=False))
