import pandas as pd, numpy as np
from scipy.stats import norm
G='/app/analysis/gwas'
fg=pd.read_csv(f'{G}/finngen_windows.tsv',sep='\t',dtype={'chrom':str})
uk=pd.read_csv(f'{G}/ukb_windows.tsv',sep='\t',dtype={'chromosome':str})
fg=fg.rename(columns={'chrom':'chr','pval':'p','sebeta':'se','af_alt':'eaf','rsids':'rsid'})
uk=uk.rename(columns={'chromosome':'chr','p_value':'p_uk','standard_error':'se_uk','effect_allele_frequency':'eaf_uk','rs_id':'rsid_ukb'})
fg['variant']=fg.chr+':'+fg.pos.astype(str)+':'+fg.ref+':'+fg.alt
# merge on position, resolve allele orientation to FinnGen ref->alt
m0=fg.merge(uk,left_on=['chr','pos','locus'],right_on=['chr','base_pair_location','locus'],how='inner',suffixes=('','_uk'))
def orient(df):
    same=(df.effect_allele==df.alt)&(df.other_allele==df.ref)
    swap=(df.effect_allele==df.ref)&(df.other_allele==df.alt)
    df=df[same|swap].copy()
    df['beta_h']=np.where(same[same|swap],df.beta_uk,-df.beta_uk)
    df['eaf_h']=np.where(same[same|swap],df.eaf_uk,1-df.eaf_uk)
    df['orient']=np.where(same[same|swap],1,-1)
    return df
m0=orient(m0)
w1=1/m0.se**2; w2=1/m0.se_uk**2
m0['meta_beta']=(m0.beta*w1+m0.beta_h*w2)/(w1+w2)
m0['meta_se']=np.sqrt(1/(w1+w2))
m0['meta_p']=2*norm.sf(np.abs(m0.meta_beta/m0.meta_se))
m0.to_csv(f'{G}/meta_windows.tsv',sep='\t',index=False)
rows=[]
for locus in sorted(fg.locus.unique()):
    f=fg[fg.locus==locus]; u=uk[uk.locus==locus]; m=m0[m0.locus==locus]
    fi=f.loc[f.p.idxmin()]; ui=u.loc[u.p_uk.idxmin()]; mi=m.loc[m.meta_p.idxmin()]
    rep=m[m.variant==fi.variant]
    rows.append(dict(locus=locus,
      fg_n=len(f), fg_min_p=float(fi.p), fg_lead=fi.variant, fg_lead_rsid=fi.rsid, fg_beta=float(fi.beta), fg_eaf=float(fi.eaf),
      fg_sidak=1-(1-float(fi.p))**len(f),
      uk_n=len(u), uk_min_p=float(ui.p_uk), uk_lead=f"{ui.chr}:{int(ui.base_pair_location)}:{ui.other_allele}:{ui.effect_allele}", uk_lead_rsid=ui.rsid_ukb, uk_beta=float(ui.beta),
      uk_sidak=1-(1-float(ui.p_uk))**len(u),
      shared_n=len(m), meta_min_p=float(mi.meta_p), meta_lead=mi.variant, meta_beta=float(mi.meta_beta),
      fg_lead_uk_p=float(rep.p_uk.iloc[0]) if len(rep) else np.nan,
      fg_lead_uk_beta=float(rep.beta_h.iloc[0]) if len(rep) else np.nan,
      same_direction=bool(np.sign(rep.beta_h.iloc[0])==np.sign(fi.beta)) if len(rep) else None))
r=pd.DataFrame(rows)
pd.set_option('display.width',260); pd.set_option('display.max_columns',40)
print(r[['locus','fg_n','fg_min_p','fg_lead_rsid','fg_beta','fg_sidak','uk_min_p','uk_lead_rsid','uk_sidak','shared_n','meta_min_p','fg_lead_uk_p','same_direction']].to_string(index=False))
r.to_csv(f'{G}/locus_summary.tsv',sep='\t',index=False)
print('\nsaved')
