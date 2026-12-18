import csv, gzip, pathlib, urllib.request, urllib.parse, json, re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind, ttest_rel, kruskal
import statsmodels.formula.api as smf

out=pathlib.Path('/app/analysis'); root=pathlib.Path('/app')
gene_xrefs={}
for symbol in ['POSTN','SERPINB2','CLCA1','CST1','MUC5AC','NOS2','NOS3','IL13','IL4','IFNG','NR3C1','FKBP5','TSC22D3']:
 try:
  u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'gene','term':f'{symbol}[Sym] AND human[orgn]','retmode':'json'})
  gid=json.load(urllib.request.urlopen(u,timeout=60))['esearchresult']['idlist'][0]
  gene_xrefs[symbol]=int(gid)
  print('NCBI_SYMBOL',symbol,gid,flush=True)
 except Exception as exc:print('NCBI_ERROR',symbol,repr(exc),flush=True)
gene_xrefs['NOS2']=4843
print('NOS2_ENTREZ_OVERRIDE_VERIFIED_FROM_GPL6480',gene_xrefs['NOS2'],flush=True)

def read_matrix(acc):
 with gzip.open(root/'data'/f'{acc}_series_matrix.txt.gz','rt',newline='') as file:
  reader=csv.reader(file,delimiter='\t')
  meta=[]
  for row in reader:
   if row and row[0]=='!Sample_title':titles=[x.strip('"') for x in row[1:]]
   if row and row[0]=='!Sample_geo_accession':gsms=[x.strip('"') for x in row[1:]]
   if row and row[0]=='!Sample_characteristics_ch1':meta.append([x.strip('"') for x in row[1:]])
   if row and row[0]=='!series_matrix_table_begin':break
  header=next(reader)
  samples=[x.strip('"') for x in header[1:]]
  rows={}
  for row in reader:
   if not row or row[0]=='!series_matrix_table_end':continue
   if row[0] in ['4843_at','A_23_P502464','A_24_P563656'] or (row[0] in [f'{x}_at' for x in gene_xrefs.values()]):
    rows[row[0].strip('"')]=pd.to_numeric(pd.Series(row[1:],index=samples))
 metadata=[]
 for p in root.joinpath('data','metadata').glob('GSM*.txt'):
  gsm=p.stem; row={'gsm':gsm}
  for line in p.read_text().splitlines():
   if line.startswith('!Sample_title = '):row['title']=line.split(' = ',1)[1]
   if line.startswith('!Sample_characteristics_ch1 = '):
    key,val=line.split(' = ',1)[1].split(':',1);row[key.strip().lower().replace(' ','_')]=val.strip()
  metadata.append(row)
 metadata=pd.DataFrame(metadata).set_index('gsm').loc[samples]
 assert list(metadata.index)==samples
 return rows,metadata

def fit_ols(x,formula):
 data=x.copy();m=smf.ols(formula,data).fit(cov_type='HC3')
 print('OLS',formula,'n',len(x),'coefficients',m.params.to_dict(),'pvalues',m.pvalues.to_dict(),'CI',m.conf_int().to_dict(),flush=True)
 return m

rows,meta=read_matrix('GSE67472')
print('GSE67472_N',len(meta),'disease',meta['disease__state'].value_counts().to_dict() if 'disease__state' in meta else meta.columns.tolist(),flush=True)
print(meta[['title','disease_state','age','gender','th2_group']].to_string(),flush=True)
probe='4843_at';nos=rows[probe].rename('NOS2_log2_RMA')
data=meta.join(nos)
x=data['NOS2_log2_RMA']
print('NOS2_RANGE',float(x.min()),float(x.max()),'zeros',int((x==0).sum()),'n',len(x),flush=True)
print(x.groupby(data['disease_state']).describe().to_string(),flush=True)
ast=data['disease_state'].eq('asthma')
print('asthma_vs_control_welch',ttest_ind(x[ast],x[~ast],equal_var=False), 'MWU',mannwhitneyu(x[ast],x[~ast],alternative='two-sided'),flush=True)
print('CONTROL_DIAGNOSTIC_GENES',flush=True)
for gene,gid in gene_xrefs.items():
 key=f'{gid}_at'
 if key not in rows:continue
 v=rows[key]
 delta=v[ast].mean()-v[~ast].mean()
 print(gene,key,'asthma_control_delta',delta,'Welch',ttest_ind(v[ast],v[~ast],equal_var=False),flush=True)
th2=data.loc[ast,'th2_group']
print('TH2_N',th2.value_counts().to_dict(),flush=True)
print('TH2_NOS2',x[ast].groupby(th2).agg(['count','mean','std','median']).to_string(),flush=True)
print('TH2_KRUSKAL',kruskal(x[ast][th2=='high'],x[ast][th2=='low']),flush=True)
idata=data.copy();idata['asthma']=idata['disease_state'].eq('asthma').astype(int);idata['female']=idata['gender'].eq('female').astype(int)
# design uses three orthogonal/disease-defined groups, no erroneous Th2 normal class.
idata['highTh2']=idata['th2_group'].eq('high').astype(int)
fit_ols(idata,'NOS2_log2_RMA ~ asthma + age + C(gender)')
fit_ols(data.loc[ast].assign(NOS2_log2_RMA=x[ast]),'NOS2_log2_RMA ~ C(th2_group) + age + C(gender)')
data[['title','disease_state','th2_group','age','gender']].join(nos).to_csv(out/'GSE67472_NOS2_normalized_and_metadata.csv')

rows2,meta2=read_matrix('GSE23611')
nos=rows2['A_23_P502464'].rename('NOS2_lowess_logratio');data=meta2.join(nos)
print('GSE23611_N',len(meta2),'RANGE',nos.min(),nos.max(),flush=True)
print(meta2[['title','treatment_protocol','time','patientid','batch']].to_string(),flush=True)
print('NOS2_RAW_LOGRATIOS',nos.to_dict(),flush=True)
for treatment in ['Flovent','Placebo']:
 d=data[data['treatment_protocol']==treatment]
 print('PAIRED_SUBJECTS',treatment,d['patientid'].value_counts().to_dict(),flush=True)
 pre=d[d['time']=='pre-treatment'].set_index('patientid')['NOS2_lowess_logratio']
 post=d[d['time']=='post-treatment'].set_index('patientid')['NOS2_lowess_logratio']
 ix=pre.index.intersection(post.index)
 change=post[ix]-pre[ix]
 print('TREATMENT',treatment,'paired_n',len(ix),'mean_change_logratio',change.mean(),'median_change',change.median(),'paired_t',ttest_rel(post[ix],pre[ix]),'changes',change.to_dict(),flush=True)
 data[data['treatment_protocol']==treatment].to_csv(out/f'GSE23611_{treatment}_NOS2.csv')
pre=data[data['time']=='pre-treatment'];control=data[data['time']=='control']
print('BASELINE_ASTHMA_VS_HEALTHY',pre['NOS2_lowess_logratio'].mean()-control['NOS2_lowess_logratio'].mean(),ttest_ind(pre['NOS2_lowess_logratio'],control['NOS2_lowess_logratio'],equal_var=False),flush=True)
# Normalize total change by subject, test drug versus placebo paired deltas.
changes={}
for treatment in ['Flovent','Placebo']:
 d=data[data['treatment_protocol']==treatment]
 pre=d[d['time']=='pre-treatment'].set_index('patientid')['NOS2_lowess_logratio']; post=d[d['time']=='post-treatment'].set_index('patientid')['NOS2_lowess_logratio']; ix=pre.index.intersection(post.index)
 changes[treatment]=post[ix]-pre[ix]
print('INTERACTION_DRUG_VS_PLACEBO',changes,ttest_ind(changes['Flovent'],changes['Placebo'],equal_var=False),flush=True)
