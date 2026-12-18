import gzip,csv
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, rankdata, ttest_ind
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.metrics import roc_auc_score

raw='analysis/data/GSE32537_series_matrix.txt.gz'
metadata=[]; values=[]
with gzip.open(raw,'rt') as f:
 reader=csv.reader(f,delimiter='\t')
 for row in reader:
  if not row: continue
  if row[0].startswith('!Sample_geo_accession') or row[0].startswith('!Sample_characteristics_ch1'):
   metadata.append(row)
  if row[0]=='!series_matrix_table_begin': break
 ids=next(reader)[1:]
 for line in f:
  if not line.strip() or line.startswith('!series_matrix_table_end'):continue
  values.append(line.rstrip('\n').split('\t'))
x=pd.DataFrame.from_records(values,columns=['probe']+ids).set_index('probe').astype(float).T
meta=pd.DataFrame(index=ids)
for row in metadata:
 if row[0]=='!Sample_geo_accession':continue
 parts=[v.split(':',1) for v in row[1:]]
 key=parts[0][0].strip().replace(' ', '_')
 meta[key]=[v[1].strip() if len(v)>1 else np.nan for v in parts]
meta['diagnosis']=meta['final_diagnosis'].replace({'IPF/UIP':'IPF'})
meta['sex']=pd.Categorical(meta['gender'],categories=['Female','Male'])
meta['smoker']=(meta['smoking_status']!='nonsmoker').astype(float)
meta.loc[meta['smoking_status']=='--','smoker']=np.nan
for k in ['age','rin','pack_years',"st._george's_total_score",'fvc_pre-bronchodilator_%_predicted','dlco_%_predicted']:
 if k in meta:meta[k]=pd.to_numeric(meta[k],errors='coerce')
ann=[]
with gzip.open('analysis/data/GPL6244.annot.gz','rt') as f:
 reader=csv.reader(f,delimiter='\t')
 for row in reader:
  if row and row[0]=='ID':columns=row
  if len(row)>2 and (row[2]=='TNIK' or row[2] in ['MST1','MST2','MST3','MST4','MAP4K1','MAP4K2','MAP4K3','MAP4K4','MAP4K5','TAOK1','TAOK2','TAOK3','COL1A1','COL3A1','ACTA2','FAP','POSTN','THY1','PDGFRA','PDGFRB']):
   ann.append([row[0],row[2],row[3]])
print('ARRAY',x.shape, 'IPF', (meta.diagnosis=='IPF').sum(),'control',(meta.diagnosis=='control').sum())
print('annotation',ann)
print('diagnoses',meta.diagnosis.value_counts().to_dict())
print('IPF unique metadata subjects assumption: one sample per subject in series metadata')
ann=pd.DataFrame(ann,columns=['probe','gene','entrez'])
ann=ann[ann.probe.isin(x.columns)].copy()
print('Annotation expressions:')
print(x[ann.probe].describe().T[['mean','std','min','max']].join(ann.set_index('probe')[['gene']]).to_string())
sel=ann[ann.gene=='TNIK'].iloc[0]
y=x[sel.probe]
rank=np.mean([rankdata(x[p]) for p in ann.probe],axis=0) if False else None
res=[]
rx=pd.DataFrame({p:rankdata(x[p]) for p in x.columns},index=x.index)
markers=ann[ann.gene.isin(['COL1A1','COL3A1','ACTA2','FAP','POSTN','THY1','PDGFRA','PDGFRB'])]
fibscore=rx[markers.probe].mean(axis=1)
fibscore=(fibscore-fibscore.mean())/fibscore.std()
meta['fibroblast_marker_rank_score']=fibscore
for group in ['all','IPF_only']:
 q=(meta.diagnosis!='control') if group=='IPF_only' else np.ones(len(meta),bool)
 if group=='all':q=np.ones(len(meta),bool)
 print(group,'TNIK-fibroblast marker score',spearmanr(y[q],fibscore[q]))
ipf=meta.diagnosis=='IPF'; ctl=meta.diagnosis=='control'; other=~ipf & ~ctl
print('IPF TNIK mean sd', y[ipf].mean(),y[ipf].std(),'control',y[ctl].mean(),y[ctl].std(),'other',y[other].mean(),y[other].std())
print('TNIK case-control MW two-sided',mannwhitneyu(y[ipf],y[ctl],alternative='two-sided'))
print('TNIK case-control AUROC/up probability',roc_auc_score(ipf,y),'MW greater',mannwhitneyu(y[ipf],y[ctl],alternative='greater'))
for g in sorted(meta.loc[other,'diagnosis'].unique()):
 z=meta.diagnosis==g
 print('disease subgroup',g,z.sum(),'TNIK',y[z].mean(),y[z].std(),'vs control MW',mannwhitneyu(y[z],y[ctl]))
# OLS, HC3 covariate-adjusted case-control association
m=meta.loc[ipf|ctl].copy(); m['y']=y[ipf|ctl].values
m['ipf']=(m.diagnosis=='IPF').astype(int)
m['sex_Male']=(m.sex=='Male').astype(int)
cols=['ipf','age','sex_Male','smoker']
fit=sm.OLS(m.y,sm.add_constant(m[cols]),missing='drop').fit(cov_type='HC3')
print('Adjusted IPF vs control OLS HC3: coefficient, CI', fit.params.to_dict(),fit.conf_int().loc['ipf'].tolist(),fit.pvalues['ipf'])
# severity within IPF: joint LF plus one parameter per covariate, complete records per endpoint
for outcome in ['fvc_pre-bronchodilator_%_predicted','dlco_%_predicted',"st._george's_total_score"]:
 m=meta.loc[ipf].copy();m['outcome']=m[outcome];m['y']=y[ipf].values;m['sex_Male']=(m.sex=='Male').astype(int)
 cols=['outcome','age','sex_Male','smoker']
 fit=sm.OLS(m.y,sm.add_constant(m[cols]),missing='drop').fit(cov_type='HC3')
 u=m[['outcome','y']].dropna().outcome
 print('IPF severity',outcome,'n',fit.nobs,'coef',fit.params['outcome'],'CI',fit.conf_int().loc['outcome'].tolist(),'p',fit.pvalues['outcome'],'unadjusted_spearman',spearmanr(y.loc[u.index],u))
# all transcript comparisons to TNIK (effect distribution)
ipf_y=x.loc[ipf];ctl_y=x.loc[ctl]
t,p=ttest_ind(ipf_y,ctl_y,equal_var=False,axis=0)
lf=ipf_y.mean()-ctl_y.mean()
q=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'probe':x.columns,'IPF_mean':ipf_y.mean().values,'control_mean':ctl_y.mean().values,'delta':lf.values,'t':t,'p':p,'BH_q':q})
res=res.merge(ann,on='probe',how='left')
print('TNIK transcript rank by two-sided Welch t p:',(res.p<res.loc[res.probe==sel.probe,'p'].iloc[0]).sum()+1,'of',len(res), 'BH_q',res.loc[res.probe==sel.probe,'BH_q'].iloc[0])
res.sort_values('p').to_csv('analysis/results/GSE32537_all_transcript_ipf_control.csv',index=False)
meta.join(y.rename('TNIK')).to_csv('analysis/results/GSE32537_sample_statistics.csv')
# sample-split permutation label stratified receiver operating; AUROC direction probability
rng=np.random.default_rng(813)
a=roc_auc_score(ipf,y)
perm=np.array([roc_auc_score(ipf,rng.permutation(y.values)) for _ in range(10000)])
print('AUROC permutation centered',np.mean(abs(perm-.5)>=abs(a-.5)),perm.mean())
# model residualized severity using ranks as secondary sensitivity
m=meta.loc[ipf].copy();m['y']=y[ipf].values;m['sex_Male']=(m.sex=='Male').astype(int)
for outcome in ['fvc_pre-bronchodilator_%_predicted','dlco_%_predicted',"st._george's_total_score"]:
 m['outcome']=rankdata(pd.to_numeric(m[outcome],errors='coerce'),nan_policy='omit') if False else pd.to_numeric(m[outcome],errors='coerce').rank()
 fit=sm.OLS(m.y,sm.add_constant(m[['outcome','age','sex_Male','smoker']]),missing='drop').fit(cov_type='HC3')
 print('rank severity',outcome,fit.params['outcome'],fit.pvalues['outcome'])
