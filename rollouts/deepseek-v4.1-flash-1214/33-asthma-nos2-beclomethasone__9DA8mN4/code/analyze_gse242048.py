import gzip,numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
# parse matrix
with gzip.open('/app/analysis/data/GSE242048_meta.gz','rt',errors='replace') as f:lines=f.readlines()
titles=next([x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('!Sample_title'))
gsms=next([x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('!Sample_geo_accession'))
tissue=trt=None
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  vals=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
  if vals[0].startswith('tissue:'):tissue=[x.replace('tissue: ','') for x in vals]
  elif vals[0].startswith('treatment:'):trt=[x.replace('treatment: ','') for x in vals]
# file columns correspond sample IDs in titles brackets
with gzip.open('/app/analysis/data/GSE242048_norm.txt.gz','rt') as f:
 header=f.readline().rstrip('\n').split('\t'); arr=np.empty((83,len(header)-1));ids=[]
 for i,l in enumerate(f):
  if i>=83:break
  v=l.rstrip('\n').split('\t');ids.append(v[0]);arr[i]=[float(x) for x in v[1:]]
# Actually reload all rows to find NOS2 entrez 4843
with gzip.open('/app/analysis/data/GSE242048_norm.txt.gz','rt') as f:
 h=f.readline();idx=[]
 for l in f:
  v=l.rstrip('\n').split('\t')
  if v[0]=='4843':x=np.array([float(y) for y in v[1:]]);break
# map file col to sample titles: extract bracket ID from title
sid=[t.split('[')[-1].rstrip(']') for t in titles]
col_sid=header[1:]; assert set(sid)==set(col_sid)
# reorder meta by file col
sm=pd.DataFrame({'sample_id':sid,'tissue':['BIOPSY' if 'BIOPSY' in t.upper() else 'BRUSHING' for t in next([x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('!Sample_source_name_ch1'))],'trt':trt,'gsm':gsms}).set_index('sample_id')
meta=sm.loc[col_sid].reset_index();x=x.astype(float)
print('cols',len(x),'tissues',meta.tissue.value_counts().to_dict(),'trt',meta.trt.value_counts().to_dict());print(pd.crosstab(meta.tissue,meta.trt))
# note file sample IDs vs meta column IDs inspect tissue/group assignment; treatment groups headings from file order should match meta titles
# Compare mean NOS2 by tissue/treatment; normalize within tissue by median, analyze paired changes using subject IDs? titles have only sample IDs no subject directly; GSMs sequential pairs infer donor pairs from title IDs maybe D0 and W4 are neighboring in file
# Use unpaired and paired matching based on meta order: each patient appears as D0 and W4 adjacent except specials. We use tissue-stratified mean comparison and OLS log expression adjusting tissue; then robustlimma-like variance.
# log2
xl=np.log2(x+1)
print('NOS2 overall',x.min(),x.max(),np.isnan(x).sum())
for tis in ['BRUSHING','BIOPSY']:
 for tr in sorted(set(meta.trt)):
  m=(meta.tissue==tis)&(meta.trt==tr);print(tis,tr,'n',m.sum(),'mean log2',xl[m].mean(),'sd',xl[m].std(ddof=1),'median raw',np.median(x[m]))
# unpaired change W4_ICS vs D0_noICS stratified by tissue
for tis in ['BRUSHING','BIOPSY']:
 m0=(meta.tissue==tis)&(meta.trt=='D0_noICS');m1=(meta.tissue==tis)&(meta.trt=='W4_ICS');r=stats.ttest_ind(xl[m1],xl[m0],equal_var=False);print('welch',tis,'delta',xl[m1].mean()-xl[m0].mean(),'t',r.statistic,'p',r.pvalue,'MWU',stats.mannwhitneyu(xl[m1],xl[m0]).pvalue)
# paired by sorting within tissue groups? Pair sample_id numerical consecutive proximity likely not unique subject mapping? inspect titles
print('titles0',sm.head(20).to_string())
# global differential W4 vs D0 stratified tissue using unpaired t for BRUSHING and BIOPSY separately; for all probes load
with gzip.open('/app/analysis/data/GSE242048_norm.txt.gz','rt') as f:
 h=f.readline();a=[]
 for l in f:
  v=l.rstrip('\n').split('\t');a.append([float(y) for y in v[1:]])
A=np.array(a);Al=np.log2(A+1);print('all shape',A.shape)
for tis in ['BRUSHING','BIOPSY']:
 m0=(meta.tissue==tis)&(meta.trt=='D0_noICS');m1=(meta.tissue==tis)&(meta.trt=='W4_ICS');tt=stats.ttest_ind(Al[:,m1],Al[:,m0],axis=1,equal_var=False);pv=tt.pvalue;fdr=multipletests(pv,method='fdr_bh')[1];print('GLOBAL',tis,'n',len(pv),'FDR.05',int((fdr<.05).sum()),'FDR.1',int((fdr<.1).sum()))
 # find entrez 4843 row index from ids list; currently not saved. locate NOS2 approximate by reading ids separately later.
