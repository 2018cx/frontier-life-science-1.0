import pandas as pd, numpy as np
G='/app/analysis/gwas'
fg=pd.read_csv(f'{G}/finngen_windows.tsv',sep='\t',dtype={'chrom':str}).rename(columns={'chrom':'chr','pval':'p_fg','beta':'beta_fg','sebeta':'se_fg','rsids':'rsid_fg'})
uk=pd.read_csv(f'{G}/ukb_windows.tsv',sep='\t',dtype={'chromosome':str}).rename(columns={'chromosome':'chr','p_value':'p_uk','beta':'beta_uk','standard_error':'se_uk','rs_id':'rsid_ukb'})
for locus in ['CALCA_CALCB','CALCRL','RAMP1','TRPM8']:
    f=fg[fg.locus==locus]; u=uk[uk.locus==locus]
    print('\n############',locus)
    print('FinnGen top 5:'); print(f.nsmallest(5,'p_fg')[['pos','ref','alt','rsid_fg','p_fg','beta_fg']].to_string(index=False))
    print('UKB top 5:'); print(u.nsmallest(5,'p_uk')[['base_pair_location','other_allele','effect_allele','rsid_ukb','p_uk','beta_uk']].to_string(index=False))
    # shared by position, allele match either orientation
    m=f.merge(u,left_on=['chr','pos'],right_on=['chr','base_pair_location'])
    same=((m.alt==m.effect_allele)&(m.ref==m.other_allele)) | ((m.alt==m.other_allele)&(m.ref==m.effect_allele))
    m=m[same].copy()
    m['b_uk_h']=np.where(m.alt==m.effect_allele,m.beta_uk,-m.beta_uk)
    m['dir_conc']=np.sign(m.beta_fg)==np.sign(m.b_uk_h)
    # top shared variants by min p
    m['minp']=m[['p_fg','p_uk']].min(axis=1)
    print('shared variants:',len(m),'| sign concordance overall:',round(m.dir_conc.mean(),3))
    top=m.nsmallest(8,'minp')
    print(top[['pos','rsid_fg','rsid_ukb','p_fg','p_uk','beta_fg','b_uk_h','dir_conc']].to_string(index=False))
    # UKB lead lookup in FinnGen and vice versa
    uklead=u.loc[u.p_uk.idxmin()]
    hit=f[(f.pos==uklead.base_pair_location)]
    print('UKB lead in FinnGen:', hit[['pos','p_fg','beta_fg','rsid_fg']].to_dict('records'))
    fglead=f.loc[f.p_fg.idxmin()]
    hit2=u[u.base_pair_location==fglead.pos]
    print('FG lead in UKB:', hit2[['base_pair_location','p_uk','beta_uk','rsid_ukb']].to_dict('records'))
