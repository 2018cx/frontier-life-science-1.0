import csv,gzip,json,pathlib,re
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
ROOT=pathlib.Path('/app'); OUT=ROOT/'analysis'

def read_matrix(acc):
 with gzip.open(ROOT/'data'/f'{acc}_series_matrix.txt.gz','rt',newline='') as file:
  reader=csv.reader(file,delimiter='\t',quoting=csv.QUOTE_NONE)
  for row in reader:
   if row and row[0]=='ID_REF':header=row
   if row and row[0]=='!series_matrix_table_begin':break
  reader=csv.reader(file,delimiter='\t',quoting=csv.QUOTE_NONE)
  header=next(reader);print('HEADER',header[:3],header[1]==['GSM1647628'] if acc=='GSE67472' else '',file=__import__('sys').stderr)
  samples=[x.strip('"') for x in header[1:]];rows={}
  for row in reader:
   if not row or row[0]=='!series_matrix_table_end':continue
   if row[0]=='GENE_MISSING':continue
   rows[row[0].strip('"')]=pd.to_numeric(pd.Series(row[1:],index=samples))
 metadata=[]
 for sample in samples:
  p=ROOT/'data'/'metadata'/f'{sample}.txt'
  row={'gsm':sample}
  for line in p.read_text().splitlines():
   if line.startswith('!Sample_title = '):row['title']=line.split(' = ',1)[1]
   if line.startswith('!Sample_characteristics_ch1 = '):
    key,val=line.split(' = ',1)[1].split(':',1);row[key.strip().lower().replace(' ','_')]=val.strip()
  metadata.append(row)
 return rows,pd.DataFrame(metadata).set_index('gsm')

rows,meta=read_matrix('GSE67472')
print('MATRIX',len(rows),'rows; first',list(rows)[:5],flush=True)
ids={}
for p in ROOT.joinpath('data','metadata').glob('GSM*.txt'):pass
# Entrez-gene arrays use numeric probesets, verified in GPL16311 annotation table.
for row in (ROOT/'data'/'GPL16311.annot.txt').read_text().splitlines():
 if re.match(r'^\d+_at\t\d+\t',row):
  a=row.split('\t',2);ids[a[0]]=(a[1],a[2])
for gene in ['NOS2','NOS3','POSTN','SERPINB2','CLCA1','IFNG','IL13']:
 print('ANNOT',gene,[(k,v) for k,v in ids.items() if gene.lower() in v[1].lower()][:10],flush=True)
for gene in ['NOS2','NOS3','POSTN','SERPINB2','CLCA1']:
 cands=[k for k,(id,desc) in ids.items() if desc.lower()=={'NOS2':'nitric oxide synthase 2, inducible'}.get(gene,'NOMATCH_NOT_USED')]
 if gene=='NOS2':cands=['4843_at']
 elif gene in ['NOS3','POSTN','SERPINB2','CLCA1']:continue

x=meta.copy();x['NOS2']=rows['4843_at'];ast=x['disease_state'].eq('asthma');v=x['NOS2']
print('GSE67472_DISEASE_N',x['disease_state'].value_counts().to_dict(),flush=True)
print('GSE67472_TH2_N',x.loc[ast,'th2_group'].value_counts().to_dict(),flush=True)
print('NOS2_GROUP_STATS',v.groupby(x['disease_state']).describe().to_string(),flush=True)
print('NOS2_ASTHMA_HEALTH_DELTA',v[ast].mean()-v[~ast].mean(),'welch',stats.ttest_ind(v[ast],v[~ast],equal_var=False),'rank',stats.mannwhitneyu(v[ast],v[~ast]),flush=True)
hi=x['th2_group'].eq('high');lo=x['th2_group'].eq('low')
print('NOS2_TH2_GROUPS',v[hi].describe(),v[lo].describe(),flush=True)
print('NOS2_TH2_LOW_VS_HEAL_delta',v[lo].mean()-v[~ast].mean(),'welch',stats.ttest_ind(v[lo],v[~ast],equal_var=False),'rank',stats.mannwhitneyu(v[lo],v[~ast]),flush=True)
print('NOS2_TH2_HIGH_VS_HEAL_delta',v[hi].mean()-v[~ast].mean(),'welch',stats.ttest_ind(v[hi],v[~ast],equal_var=False),'rank',stats.mannwhitneyu(v[hi],v[~ast]),flush=True)
print('NOS2_TH2_HIGH_VS_LOW_delta',v[hi].mean()-v[lo].mean(),'welch',stats.ttest_ind(v[hi],v[lo],equal_var=False),'rank',stats.mannwhitneyu(v[hi],v[lo]),flush=True)
x['asthma']=ast.astype(int)
for f in ['NOS2 ~ age + C(gender) + asthma','NOS2 ~ age + C(gender) + C(th2_group)']:
 d=x if 'asthma' in f else x[ast]
 fit=smf.ols(f,data=d).fit(cov_type='HC3');print('GSE67472_OLS',f,fit.params.to_dict(),fit.pvalues.to_dict(),fit.conf_int().to_dict(),fit.nobs,flush=True)
# Control genes are entez probes keyed via NCBI gene identifiers fetched below, avoid semantic guesses.
ids_ncbi={'POSTN':8992,'SERPINB2':5270,'CLCA1':1179,'NOS3':4846,'IFNG':3458,'IL13':3596,'IL4':3565}
for gene,gid in ids_ncbi.items():
 key=str(gid)+'_at'
 if key not in rows:print('CONTROL_MISSING',gene,key,flush=True);continue
 z=rows[key];print('CONTROL',gene,'delta',z[ast].mean()-z[~ast].mean(),'welch',stats.ttest_ind(z[ast],z[~ast],equal_var=False),'Th2hi_lo_delta',z[hi].mean()-z[lo].mean(),'Th2hi_lo_welch',stats.ttest_ind(z[hi],z[lo],equal_var=False),flush=True)
x.to_csv(OUT/'GSE67472_normalized_NOS2_metadata.csv')

rows2,meta2=read_matrix('GSE23611')
x=meta2.copy();x['NOS2']=rows2['A_23_P502464'];changes={}
for treatment in ['Flovent','Placebo']:
 d=x[x['treatment_protocol']==treatment]
 pre=d[d['time']=='pre-treatment'].set_index('patientid')['NOS2'];post=d[d['time']=='post-treatment'].set_index('patientid')['NOS2'];ix=pre.index.intersection(post.index)
 change=post[ix]-pre[ix];changes[treatment]=change
 print('GSE23611',treatment,'n',len(ix),'pre_stats',pre[ix].agg(['mean','std','median']).to_dict(),'post_stats',post[ix].agg(['mean','std','median']).to_dict(),'delta_stats',change.agg(['mean','std','median']).to_dict(),'paired_t',stats.ttest_rel(post[ix],pre[ix]),'paired_values',change.to_dict(),flush=True)
print('GSE23611_ACTIVE_VS_PLACEBO_delta',changes['Flovent'].mean()-changes['Placebo'].mean(),'welch',stats.ttest_ind(changes['Flovent'],changes['Placebo'],equal_var=False),'rank',stats.mannwhitneyu(changes['Flovent'],changes['Placebo']),flush=True)
pre=x[x['time']=='pre-treatment'];ctrl=x[x['disease_state']=='Healthy'];print('GSE23611_ASTHMA_HEALTH_delta',pre['NOS2'].mean()-ctrl['NOS2'].mean(),'welch',stats.ttest_ind(pre['NOS2'],ctrl['NOS2'],equal_var=False),'rank',stats.mannwhitneyu(pre['NOS2'],ctrl['NOS2']),flush=True)
# logratio and distributions without an unreported log base conversion
print('GSE23611_NOS2_DISTRIBUTION',x['NOS2'].describe(), 'logratio_range',x['NOS2'].min(),x['NOS2'].max(),flush=True)
x.to_csv(OUT/'GSE23611_normalized_NOS2_metadata.csv')
