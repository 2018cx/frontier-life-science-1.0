"""Domain distribution and enrichment of MYH7 ClinVar variants."""
import pandas as pd, re, json, numpy as np
from scipy.stats import fisher_exact, binomtest
u=pd.read_csv('/app/data/clinvar_MYH7_unique.tsv',sep='\t',low_memory=False)
pat=re.compile(r'p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)')
u['ppos']=u['Name'].str.extract(pat)[1].astype(float)
u['hcm']=u['PhenotypeList'].fillna('').str.contains('hypertrophic cardiomyopathy',case=False,regex=False)
u['plp']=u['ClinicalSignificance'].isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])
u['highconf']=u['ReviewStatus'].isin(['reviewed by expert panel','criteria provided, multiple submitters, no conflicts'])
# domain intervals from UniProt JSON, plus non-overlapping bins
bins=[('N-terminal/SH3-like',1,84),('motor',85,778),('IQ',779,838),('coiled-coil tail',839,1935)]
def dom(p):
    if pd.isna(p): return 'unparsed'
    for n,a,b in bins:
        if a<=p<=b: return n
    return 'other'
u['domain']=u.ppos.map(dom)
rows=[]
for label,mask in [('all_unique',pd.Series(True,index=u.index)),('HCM_any',u.hcm),('HCM_PLP',u.hcm&u.plp),('HCM_PLP_highconf',u.hcm&u.plp&u.highconf),('all_PLP',u.plp)]:
    x=u[mask]
    for n,a,b in bins:
        k=(x.domain==n).sum(); N=len(x); L=b-a+1
        rows.append({'set':label,'domain':n,'n_variants':int(k),'n_set':int(N),'domain_length':L,'fraction':k/N if N else np.nan,'expected_fraction':L/1935,'fold':(k/N)/(L/1935) if N else np.nan})
res=pd.DataFrame(rows)
res.to_csv('/app/data/clinvar_domain_distribution.tsv',sep='\t',index=False)
print(res.to_string(index=False))
# Fisher tests for motor vs rest, using parsed protein positions and sequence length
for label,mask in [('HCM_PLP',u.hcm&u.plp),('HCM_PLP_highconf',u.hcm&u.plp&u.highconf),('all_PLP',u.plp)]:
 x=u[mask & u.ppos.notna()]
 motor=x.domain.eq('motor').sum(); n=len(x); m=778-85+1; L=1935
 table=[[motor,n-motor],[m-motor,L-m-(n-motor)]]
 odds,p=fisher_exact(table,alternative='greater')
 print(label,'parsed',n,'motor',motor,'expected',n*m/L,'fold',(motor/n)/(m/L),'OR',odds,'p',p)
# contact pocket enrichment
contact=[164,167,168,666,710,711,712,713,721,722,770,774]
h=u[u.hcm&u.plp&u.ppos.notna()]
k=h.ppos.isin(contact).sum(); n=len(h); m=len(contact); L=1935
table=[[k,n-k],[m-k,L-m-(n-k)]]
odds,p=fisher_exact(table,alternative='greater')
print('pocket',{'n':n,'k':k,'expected':n*m/L,'fold':(k/n)/(m/L),'OR':odds,'p':p,'binom_p':binomtest(k,n,m/L,alternative='greater').pvalue})
