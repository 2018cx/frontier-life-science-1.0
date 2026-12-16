import sys, json; sys.path.insert(0,'/app/analysis')
import pandas as pd, numpy as np, requests, net
T='/app/analysis/tables'
ur=pd.read_csv(f'{T}/region_panukbb_urate_chr2_31-32Mb.tsv', sep='\t')
ur['pos']=ur['pos'].astype(int)
ur['key']=ur['pos'].astype(str)+'_'+ur['ref']+'_'+ur['alt']
ur['beta']=pd.to_numeric(ur['beta_meta'],errors='coerce'); ur['se']=pd.to_numeric(ur['se_meta'],errors='coerce')
ur['p']=10**(-pd.to_numeric(ur['neglog10_pval_meta'],errors='coerce'))
ur['beta_EUR']=pd.to_numeric(ur['beta_EUR'],errors='coerce'); ur['se_EUR']=pd.to_numeric(ur['se_EUR'],errors='coerce')
ur['p_EUR']=10**(-pd.to_numeric(ur['neglog10_pval_EUR'],errors='coerce'))
ur['af_EUR']=pd.to_numeric(ur['af_EUR'],errors='coerce')
g=pd.read_csv(f'{T}/region_finngen_M13_GOUT_chr2_31-32Mb.tsv', sep='\t')
g['pos']=g['pos'].astype(int); g['key']=g['pos'].astype(str)+'_'+g['ref']+'_'+g['alt']
for c in ['pval','beta','sebeta','af_alt']: g[c]=pd.to_numeric(g[c],errors='coerce')

eq=pd.read_csv(f'{T}/gtex_v8_XDH_significant_eqtl.tsv', sep='\t')
eq['pos']=eq['variantId'].str.split('_').str[1].astype(int)
eq['key']=eq['variantId'].str.split('_').str[1]+'_'+eq['variantId'].str.split('_').str[2]+'_'+eq['variantId'].str.split('_').str[3]

S=requests.Session()
fm=[]
for page in range(1):
    r=S.get('https://gtexportal.org/api/v2/association/fineMapping', params={'gencodeId':'ENSG00000158125.9','datasetId':'gtex_v8','itemsPerPage':250,'page':page}, timeout=(10,90))
    fm=r.json()['data']
fm=pd.DataFrame(fm)
fm['key']=fm['variantId'].str.split('_').str[1]+'_'+fm['variantId'].str.split('_').str[2]+'_'+fm['variantId'].str.split('_').str[3]
fm.to_csv(f'{T}/gtex_v8_XDH_finemap.tsv', sep='\t', index=False)

print('=== GTEx v8 DAP-G fine-mapped XDH eQTL credible sets + urate/gout lookups ===')
j=fm.merge(ur[['key','af_EUR','beta','se','p','beta_EUR','se_EUR','p_EUR']], on='key', how='left')
j=j.merge(g[['key','beta','sebeta','pval','af_alt']].rename(columns={'beta':'beta_gout','sebeta':'se_gout','pval':'p_gout','af_alt':'af_gout'}), on='key', how='left')
j['pip']=j['pip'].astype(float)
print(j[['tissueSiteDetailId','variantId','pip','setSize','beta','se','p','beta_EUR','p_EUR','beta_gout','p_gout']].sort_values(['tissueSiteDetailId','pip'],ascending=[True,False]).to_string(index=False))

print()
print('=== lead significant eQTL per tissue + urate/gout ===')
lead=eq.sort_values('pValue').groupby('tissueSiteDetailId').first().reset_index()
lead['key']=lead['key'].astype(str)
l=lead.merge(ur[['key','af_EUR','beta','se','p','beta_EUR','se_EUR','p_EUR']], on='key', how='left')
l=l.merge(g[['key','beta','sebeta','pval']].rename(columns={'beta':'beta_gout','sebeta':'se_gout','pval':'p_gout'}), on='key', how='left')
print(l[['tissueSiteDetailId','variantId','pValue','nes','beta','se','p','beta_gout','p_gout']].to_string(index=False))

print()
print('=== urate association at the 12 GTEx tissues lead eQTLs (how many reach p<0.05 for urate) ===')
print('n lead eQTLs with urate p<0.05:', (l['p']<0.05).sum(), 'of', l['p'].notna().sum())
