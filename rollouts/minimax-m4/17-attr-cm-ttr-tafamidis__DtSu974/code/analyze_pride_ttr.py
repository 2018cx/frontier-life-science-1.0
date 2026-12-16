import pandas as pd, numpy as np, re, json, os
from scipy import stats
from sklearn.metrics import roc_auc_score
meta=pd.read_excel('/app/data/raw/pride/PXD058715_metadata.xlsx')
rep=pd.read_excel('/app/data/raw/pride/PXD058715_report.xlsx')
q=[c for c in rep.columns if 'PG.Quantity' in c]
def raw_from_col(c):
    # [n] filename.d.PG.Quantity -> filename.d
    x=re.sub(r'^\[\d+\]\s*','',c)
    return x.replace('.PG.Quantity','')
meta['report_raw']=meta['Raw_Filename'].str.replace('.tar$','',regex=True)
colmap={raw_from_col(c):c for c in q}
meta['quantity_col']=meta['report_raw'].map(colmap)
print('metadata',len(meta),'mapped',meta.quantity_col.notna().sum(),'missing',meta.loc[meta.quantity_col.isna(),'Raw_Filename'].tolist()[:10])
# TTR and controls
rows={}
for i,r in rep.iterrows():
 g=str(r.get('PG.Genes',''))
 if g in ['TTR','IGKC','IGLC1','IGLC2','IGLC3','APOA1','APOA2','LYZ','SAA1','SAA2','B2M','ALB']:
  rows[g]=r
print('rows',[(k,v['PG.ProteinGroups'],v['PG.ProteinDescriptions']) for k,v in rows.items()])
out=meta.copy()
for g,r in rows.items():
 out[g]=out['quantity_col'].map(lambda c: r[c] if pd.notna(c) else np.nan)
out.to_csv('/app/analysis/tables/pride_ttr_tissue_quantities.tsv',sep='\t',index=False)
# group summaries
for g in rows:
 print('\n',g)
 for grp,df in out.groupby('Case_Type'):
  x=df[g].dropna().astype(float)
  print(grp,len(x),'median',np.median(x),'mean',np.mean(x),'log2median',np.median(np.log2(x)))
# stats ATTR vs AL
res=[]
for g in rows:
 a=out.loc[out.Case_Type=='ATTR',g].dropna().astype(float); b=out.loc[out.Case_Type=='AL',g].dropna().astype(float)
 u,p=stats.mannwhitneyu(a,b,alternative='two-sided')
 auc=roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(b))],np.r_[a,b])
 # rank-biserial: 2*AUC-1
 res.append({'protein':g,'n_ATTR':len(a),'n_AL':len(b),'median_ATTR':np.median(a),'median_AL':np.median(b),'fold_median':np.median(a)/np.median(b),'mannwhitney_p':p,'auc_ATTR_vs_AL':auc,'rank_biserial':2*auc-1})
res=pd.DataFrame(res); res.to_csv('/app/analysis/tables/pride_ttr_tissue_stats.tsv',sep='\t',index=False); print('\nSTATS\n',res.to_string(index=False))
# log2 TTR distribution and bootstrap CI for fold median
rng=np.random.default_rng(7); a=out.loc[out.Case_Type=='ATTR','TTR'].dropna().values; b=out.loc[out.Case_Type=='AL','TTR'].dropna().values
boots=[]
for _ in range(20000): boots.append(np.median(rng.choice(a,len(a),replace=True))/np.median(rng.choice(b,len(b),replace=True)))
print('TTR fold median bootstrap 95%',np.percentile(boots,[2.5,50,97.5]))
# detection thresholds / quantiles
print('TTR ATTR quantiles',np.percentile(a,[0,25,50,75,100])); print('TTR AL quantiles',np.percentile(b,[0,25,50,75,100]))
