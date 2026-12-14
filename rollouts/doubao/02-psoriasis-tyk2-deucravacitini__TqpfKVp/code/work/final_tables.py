import pandas as pd, numpy as np, json
fg=pd.read_csv('data/gwas/finngen_R12_L12_PSORIASIS_tyk2_region.tsv',sep='\t')
uk=pd.read_csv('data/gwas/neale_UKB_L40_tyk2_region.tsv',sep='\t')
uk[['chr','pos','ref','alt']]=uk['variant'].str.split(':',expand=True); uk['pos']=uk.pos.astype(int)
func=pd.DataFrame([
 ('rs34536443',10352442,10463118,'p.Pro1104Ala','JH1 (catalytic kinase, 897-1176)',25.0),
 ('rs12720356',10359299,10469975,'p.Ile684Ser','JH2 (pseudokinase, 589-875)',34.0),
 ('rs2304256',10364976,10475652,'p.Val362Phe','FERM (26-431)',7.34)],
 columns=['rsid','hg38','hg19','protein','domain','CADD'])
rows=[]
for _,r in func.iterrows():
    f=fg[fg.pos==r.hg38].iloc[0]; u=uk[uk.pos==r.hg19].iloc[0]
    OR=np.exp(f.beta); lo=np.exp(f.beta-1.96*f.sebeta); hi=np.exp(f.beta+1.96*f.sebeta)
    rows.append(dict(rsid=r.rsid, protein=r.protein, domain=r.domain, CADD=r.CADD,
        FG_beta=round(f.beta,3), FG_OR=round(OR,3), FG_OR95=f'{lo:.3f}-{hi:.3f}', FG_p=f.pval,
        FG_AF_case=round(f.af_alt_cases,4), FG_AF_ctrl=round(f.af_alt_controls,4),
        UKB_LPM_beta=round(u.beta,6), UKB_p=round(u.pval,4)))
tab=pd.DataFrame(rows)
print(tab.to_string(index=False))
tab.to_csv('work/functional_variant_table.tsv',sep='\t',index=False)
print('\nFinnGen regional variants p<5e-8:',(fg.pval<5e-8).sum(),'| min p:',fg.pval.min())
# independent allelic series sign test
print('protective functional alleles (FinnGen):',int((tab.FG_beta<0).sum()),'/3')
print('same direction in UKB L40:',int((tab.UKB_LPM_beta<0).sum()),'/3')
# binomial sign test 3/3
from scipy.stats import binomtest
print('one-sided sign test p =',binomtest(3,3,0.5,alternative='greater').pvalue)
