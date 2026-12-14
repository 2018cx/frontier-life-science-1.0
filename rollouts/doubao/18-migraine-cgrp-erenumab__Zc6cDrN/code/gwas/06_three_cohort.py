import pandas as pd, numpy as np
from scipy.stats import norm
G='/app/analysis/gwas'
me=pd.read_csv(f'{G}/me_windows.tsv',sep='\t',dtype={'chromosome':str})
fg=pd.read_csv(f'{G}/finngen_windows.tsv',sep='\t',dtype={'chrom':str}).rename(columns={'chrom':'chr','pos':'pos','pval':'p_fg','beta':'b_fg','sebeta':'se_fg','rsids':'rs_fg'})
uk=pd.read_csv(f'{G}/ukb_windows.tsv',sep='\t',dtype={'chromosome':str}).rename(columns={'chromosome':'chr','p_value':'p_uk','beta':'b_uk','standard_error':'se_uk','rs_id':'rs_uk'})
me=me.rename(columns={'chromosome':'chr','base_pair_location':'pos','p_value':'p_me','beta':'b_me','se':'se_me','rsid':'rs_me'})
rows=[]
for locus in sorted(fg.locus.unique()):
    f=fg[fg.locus==locus]; u=uk[uk.locus==locus]; q=me[me.locus==locus]
    qi=q.loc[q.p_me.idxmin()]
    rows.append(dict(locus=locus, me_n=len(q), me_min_p=float(qi.p_me),
        me_lead=f"{qi.chr}:{int(qi.pos)}:{qi.other_allele}:{qi.effect_allele}", me_rsid=qi.rs_me,
        me_OR=float(qi.odds_ratio), me_beta=float(qi.b_me),
        me_sidak=1-(1-float(qi.p_me))**len(q)))
r=pd.DataFrame(rows)
print(r.to_string(index=False))
r.to_csv(f'{G}/multiethnic_locus.tsv',sep='\t',index=False)
# 3-way IVW meta on harmonised shared variants (FinnGen ref/alt as reference)
def harm(u, f):
    m=u.merge(f[['chr','pos','locus','ref','alt','variant']],left_on=['chr','base_pair_location' if False else 'pos','locus'],right_on=['chr','pos','locus']) if False else None
    return m
# build position-allele keyed merge
uk['pos']=uk['base_pair_location']; u2=u=uk.copy()
fg['variant']=fg.chr+':'+fg.pos.astype(str)+':'+fg.ref+':'+fg.alt
m0=fg.merge(uk,left_on=['chr','pos','locus'],right_on=['chr','pos','locus'],how='inner',suffixes=('','_uk'))
same=((m0.effect_allele==m0.alt)&(m0.other_allele==m0.ref)); swap=((m0.effect_allele==m0.ref)&(m0.other_allele==m0.alt))
m0=m0[same|swap].copy(); m0['b_uk_h']=np.where(same[same|swap],m0.b_uk,-m0.b_uk)
# merge multiethnic on chr,pos, allele
mm=m0.merge(me[['chr','pos','locus','effect_allele','other_allele','b_me','se_me','p_me','rs_me']],on=['chr','pos','locus'],how='inner',suffixes=('','_me'))
s1=((mm.effect_allele_me==mm.alt)&(mm.other_allele_me==mm.ref)); s2=((mm.effect_allele_me==mm.ref)&(mm.other_allele_me==mm.alt))
mm=mm[s1|s2].copy(); mm['b_me_h']=np.where(s1[s1|s2],mm.b_me,-mm.b_me)
out=[]
for locus,g in mm.groupby('locus'):
    g=g[g.se_fg.notna()&g.se_uk.notna()&g.se_me.notna()&(g.se_fg>0)&(g.se_uk>0)&(g.se_me>0)]
    w=[1/g.se_fg**2,1/g.se_uk**2,1/g.se_me**2]
    b=(g.b_fg*w[0]+g.b_uk_h*w[1]+g.b_me_h*w[2])/sum(w); se=np.sqrt(1/sum(w))
    pp=pd.Series(2*norm.sf(np.abs(b/se)), index=g.index)
    i=pp.idxmin()
    out.append(dict(locus=locus, shared3=len(g), meta3_min_p=float(pp[i]), meta3_lead=g['variant'][i],
                    meta3_beta=float(b[i]), rsid=g['rs_fg'][i]))
o=pd.DataFrame(out); print('\n3-cohort IVW meta:'); print(o.to_string(index=False))
o.to_csv(f'{G}/meta3_summary.tsv',sep='\t',index=False)
