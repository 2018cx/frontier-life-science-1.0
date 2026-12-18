import sys
pass
import pandas as pd,numpy as np,pathlib,re
from scipy.stats import ttest_ind,ttest_rel,mannwhitneyu
import statsmodels.formula.api as smf
ROOT=pathlib.Path('/app');OUT=ROOT/'analysis'
expr=pd.read_csv(ROOT/'data/GSE67472_series_matrix.txt.gz',sep='\t',comment='!',index_col=0)
expr.index=expr.index.str.strip('"');expr.columns=expr.columns.str.strip('"')
print('GSE67472_TABLE',expr.shape,'NOS2',expr.loc['4843_at'].iloc[:5].to_dict(),flush=True)
rows=[]
for sample in expr.columns:
 r={'gsm':sample}
 for line in (ROOT/'data'/'metadata'/(sample+'.txt')).read_text().splitlines():
  if line.startswith('!Sample_characteristics_ch1 = '):
   k,v=line.split(' = ',1)[1].split(':',1);r[''.join(k.lower().split())]=v.strip()
 rows.append(r)
meta=pd.DataFrame(rows).set_index('gsm');meta['age']=meta['age'].astype(float);meta['NOS2']=expr.loc['4843_at'];ast=meta.diseasestate.eq('asthma');hi=ast&meta.th2group.eq('high');lo=ast&meta.th2group.eq('low')
print('ARRAY_GROUP_SIZES',meta.diseasestate.value_counts().to_dict(),meta.loc[ast,'th2group'].value_counts().to_dict(),flush=True)
for label,m in [('asthma_vs_healthy',ast),('Th2high_vs_healthy',hi),('Th2low_vs_healthy',lo),('Th2high_vs_Th2low',hi)]:
 a=meta.loc[m,'NOS2'];b=meta.loc[lo if label=='Th2high_vs_Th2low' else ~ast,'NOS2']
 print('ARRAY_NOS2',label,'n',len(a),len(b),'means',a.mean(),b.mean(),'delta',a.mean()-b.mean(),'std',a.std(),b.std(),'Welch',ttest_ind(a,b,equal_var=False),'MWU',mannwhitneyu(a,b),flush=True)
for gene,gid in {'POSTN':'8992','SERPINB2':'5270','CLCA1':'1179'}.items():
 v=expr.loc[gid+'_at'];print('GSE67472_POSCONTROL',gene,'asthma_delta',v[ast].mean()-v[~ast].mean(),'p',ttest_ind(v[ast],v[~ast],equal_var=False).pvalue,'high_low_delta',v[hi].mean()-v[lo].mean(),'p_hi_lo',ttest_ind(v[hi],v[lo],equal_var=False).pvalue,flush=True)
x=meta[ast];fit=smf.ols('NOS2 ~ age + C(gender) + C(th2group)',x).fit(cov_type='HC3');print('OLS_HIGH_VS_LOW_AGE_SEX',fit.params.to_dict(),fit.pvalues.to_dict(),fit.conf_int().to_dict(),flush=True)
meta.to_csv(OUT/'FINAL_GSE67472_NOS2_samples.csv')
# Paired allergen counts-normalized table, expected entire library log2(CPM+1).
x=pd.read_csv(ROOT/'data/allergen_BE_counts.csv.gz',index_col=0)
# Downloaded supplementary includes 42 libraries, normalized as processed by deposit; confirm CPM transform.
firstcol=x.iloc[:,0];print('ALLERGEN_SCALE',x.iloc[:5,0].to_dict(),'untransformed_CPM_max',np.expm1(float(firstcol.max())).sum(),'NOS2_total_transform',np.expm1(x.loc['ENSG00000007171',firstcol.name]),flush=True)
# Metadata GSM -> description maps the matrix lib IDs. Download via GEO if needed.
import urllib.request,time
first_search=(ROOT/'data/GSE264325_series.txt').read_text()
gsms=re.findall(r'GSM\d+',first_search)
print('ALLERGEN_GSM_COUNT',len(set(gsms)),'SERIES_LINE_OCCURRENCES',len(gsms),flush=True)
match_row=[]
for g in sorted(set(gsms),key=lambda x:int(x[3:])):
 p=ROOT/'data'/'metadata'/(g+'.txt')
 if not p.exists():
  for attempt in range(3):
   try:p.write_bytes(urllib.request.urlopen(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=full',timeout=30).read());break
   except Exception as e:
    print('RETRY',g,e,flush=True);time.sleep(2)
 r={'gsm':g}
 for line in p.read_text().splitlines():
  if line.startswith('!Sample_characteristics_ch1 = '):
   k,v=line.split(' = ',1)[1].split(':',1);r[''.join(k.lower().split())]=v.strip()
  if line.startswith('!Sample_description = '):r['lib']=line.split(' = ',1)[1]
 match_row.append(r)
m=pd.DataFrame(match_row).set_index('lib');assert set(x.columns)==set(m.index), (set(x.columns)-set(m.index))
v=x.loc['ENSG00000007171'].rename(x.index.name);m=m.loc[v.index];m['NOS2_log2CPMplus1']=v
changes=[]
for donor,sub in m.groupby('donor'):
 # duplicates are sequencing library replicates at same donor and batch: average within visit first
 if not set(sub.visit)=={'pre SBP-Ag','post SBP-Ag'}:continue
 pre=sub[sub.visit=='pre SBP-Ag'].NOS2_log2CPMplus1.mean();post=sub[sub.visit=='post SBP-Ag'].NOS2_log2CPMplus1.mean()
 changes.append((donor,pre,post,post-pre))
changes=pd.DataFrame(changes,columns=['donor','pre','post','delta']).set_index('donor')
print('ALLERGEN_PAIRED_DONORS',len(changes),'PRE_POST',changes.agg(['mean','std','median']),flush=True)
print('ALLERGEN_DELTA_STATS',ttest_rel(changes.post,changes.pre),'sign_test_positive',int((changes.delta>0).sum()),'negative',int((changes.delta<0).sum()),'exact_binomial',__import__('scipy').stats.binomtest(int((changes.delta>0).sum()),len(changes)),flush=True)
print('ALLERGEN_INDIVIDUAL_CHANGES',changes.to_dict(),flush=True)
changes.to_csv(OUT/'FINAL_allergen_paired_NOS2.csv')
m.to_csv(OUT/'FINAL_allergen_normalized_metadata.csv')
