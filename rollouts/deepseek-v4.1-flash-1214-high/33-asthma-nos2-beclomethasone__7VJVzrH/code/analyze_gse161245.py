import pandas as pd, numpy as np, gzip, glob, os, re, json
from scipy.stats import spearmanr
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
base='/app/analysis/data/GSE161245'
meta=pd.read_csv(base+'/samples.tsv',sep='\t')
# repair tissue from original matrix second characteristics col
lines=gzip.open(base+'/matrix.txt.gz','rt').read().splitlines()
gsm=[]; tissue=[]
for ln in lines:
 if ln.startswith('!Sample_geo_accession'): gsm=[x.strip('"') for x in ln.split('\t')[1:]]
 if ln.startswith('!Sample_characteristics_ch1') and 'tissue:' in ln:
  tissue=[x.strip('"').split('tissue: ')[-1] for x in ln.split('\t')[1:]]
meta['tissue']=tissue
meta=meta.set_index('geo_accession')
files=sorted(glob.glob(base+'/counts_clean/*.gz'))
frames={}
for f in files:
 gsmid=os.path.basename(f).split('_')[0]
 frames[gsmid]=pd.read_csv(f,sep='\t',header=None,index_col=0)[1]
X=pd.DataFrame(frames)
lib=X.sum(axis=0)
cpm=X/lib*1e6
log=np.log2(cpm+1)
safe=meta.reindex(X.columns)
group=safe.tissue.map({'Healthy bronchial epithelium':'Healthy','Mild asthmatic bronchial epithelium':'Mild','Moderate asthmatic bronchial epithelium':'Moderate','Severe asthmatic bronchial epithelium':'Severe'})
print('Groups:',group.value_counts().to_dict())
print('Library million range',*(lib/1e6).agg(['min','median','max']).round(2).tolist())
print('NOS2 raw count:',len(group),'samples; zeros',int((X.loc['ENSG00000007171']==0).sum()),'range',int(X.loc['ENSG00000007171'].min()),int(X.loc['ENSG00000007171'].max()))
print('NOS2 log2CPM summary:')
print(log.loc['ENSG00000007171'].groupby(group).agg(['count','mean','median','std']).round(3).to_string())

# OLS with severity score, healthy=0; report targeted and transcriptome-wide FDR
sev=group.map({'Healthy':0,'Mild':1,'Moderate':2,'Severe':3}).astype(float)
design=sm.add_constant(pd.DataFrame({'severity':sev.values},index=X.columns))
res=[]
for g,y in log.iterrows():
 fit=sm.OLS(y.values,design.values).fit()
 res.append((g,fit.params[1],fit.bse[1],fit.pvalues[1]))
r=pd.DataFrame(res,columns=['gene','beta','se','p'])
r['q_bh_all']=np.nan
ok=np.isfinite(r.p.values) & (r.se.values>0)
r.loc[ok,'q_bh_all']=multipletests(r.loc[ok,'p'],method='fdr_bh')[1]
nr=r.set_index('gene').loc['ENSG00000007171']
print('finite testable genes',int(ok.sum()),'expressed changing genes',int((r.loc[ok,'p']<0.05).sum()))
print('Severity linear slope (log2 CPM per category): beta %.4f SE %.4f p %.4g q_all %.4g rank %d/%d'%(nr.beta,nr.se,nr.p,nr.q_bh_all,(r.loc[ok,'beta'].abs()>=abs(nr.beta)).sum()+1,ok.sum()))
print('Spearman NOS2 log expression vs severity rho,p',spearmanr(sev,log.loc['ENSG00000007171']))

# binary asthma vs healthy and contrasts
asth=(group!='Healthy').astype(int)
for name,z in [('any_asthma',asth),('mild_vs_healthy',group.isin(['Mild']).astype(int)),('severe_vs_healthy',group.isin(['Severe']).astype(int)),('severe_vs_mild',None)]:
 if name=='severe_vs_mild':
  keep=group.isin(['Severe','Mild']).values; y=log.loc['ENSG00000007171'].values[keep]; zi=group[group.isin(['Severe','Mild'])].map({'Mild':0,'Severe':1}).values
 else: y=log.loc['ENSG00000007171'].values; zi=z.values
 tt=sm.OLS(y,sm.add_constant(zi)).fit()
 print(f'{name}: beta {tt.params[1]:.4f}, p {tt.pvalues[1]:.4g}, n {len(y)}')

# robust group medians pairwise Mann Whitney via scipy
from scipy.stats import mannwhitneyu
vals=log.loc['ENSG00000007171']
for a,b in [('Healthy','Mild'),('Healthy','Severe'),('Mild','Severe')]:
 aa=vals[group==a]; bb=vals[group==b]
 z=mannwhitneyu(aa,bb,alternative='two-sided')
 print(f'Mann-Whitney {a} vs {b}: delta median {bb.median()-aa.median():.4f}, p {z.pvalue:.4g}, U {z.statistic:.1f}')
