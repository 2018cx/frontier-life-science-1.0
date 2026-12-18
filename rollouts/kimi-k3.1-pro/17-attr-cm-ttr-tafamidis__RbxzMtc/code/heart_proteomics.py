import pandas as pd,numpy as np,re,json
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from pathlib import Path
p=Path('/app/data/pride')
meta=pd.read_excel(p/'Sample-MetaData.xlsx')
q=pd.read_excel(p/'P23001_158samp_kj6_Report_2.xls.xlsx')
cols=[c for c in q.columns if '.PG.Quantity' in c]
records=[]
for col in cols:
 name=col.split('.d.PG.Quantity')[0]+'.d.tar'
 name=re.sub(r'^\[[0-9]+\] ','',name)
 name=name.split(' ')[-1]
 # report strips filenames to .d rather than archived .d.tar
 name=name+'.tar' if not name.endswith('.tar') else name
 hits=meta[meta.Raw_Filename.str.replace('.tar','',regex=False)==name.replace('.tar','')]
 if len(hits)!=1:
  print('MAPPING FAILURE',col,name,len(hits));continue
 records.append((col,hits.iloc[0].Case_Type,hits.iloc[0].Sample_Name))
print('COLUMN MATCH',len(records),pd.Series([r[1] for r in records]).value_counts().to_dict())
matched=meta[meta.Raw_Filename.str.replace('.tar','',regex=False).isin([x[0].split('.d.PG.Quantity')[0].split('] ')[-1]+'.d' for x in records])]
# Robust exact match via common invariant sample/box/slide/run suffix embedded in the raw filename.
map2={}
for col in cols:
 r=re.search(r'_([0-9a-zA-Z]+)_([A-Z]+[0-9]+)_\d+_([0-9]+)\.d',col)
 if not r:continue
 sample,box,run=r.groups()
 h=meta[meta.Raw_Filename.str.contains(rf'_{sample}_{box}_1_{run}\.d\.tar$',regex=True)]
 if len(h)!=1:print('MATCH_FAILURE',col,h.Sample_Name.tolist())
 for _,m in h.iterrows():map2[col]=m.to_dict()
print('regex mappings',len(map2))
long=[]
for idx,row in q.iterrows():
 for col,m in map2.items():
  v=float(row[col]) if pd.notna(row[col]) else np.nan
  if v>0:long.append({'row':idx,'gene':row['PG.Genes'],'accession':row['PG.ProteinGroups'],'description':row['PG.ProteinDescriptions'],'intensity':v,'case_type':m['Case_Type'],'sample_name':m['Sample_Name']})
df=pd.DataFrame(long)
print('LONGTABLE',df.shape,'samples',df.sample_name.nunique(),df.case_type.value_counts().to_dict())
# log2 normalized only within a sample by median; reference pools are retained only as a descriptive reference and never n in tests.
df['log2']=np.log2(df.intensity)
median=df.groupby('sample_name').log2.transform('median')
df['log2_norm']=df.log2-median
outputs=[]
for gene,g in df.groupby('gene',dropna=False):
 a=g.loc[g.case_type=='ATTR','log2_norm'];b=g.loc[g.case_type=='AL','log2_norm']
 if len(a)==0 or len(b)==0:continue
 u,pv=mannwhitneyu(a,b,alternative='two-sided')
 increments=df.loc[g.index,'log2'].groupby(g.loc[g.index,'sample_name']).first()
 outputs.append({'gene':gene,'n_ATTR':len(a),'n_AL':len(b),'median_norm_log2_ATTR':a.median(),'median_norm_log2_AL':b.median(),'delta_median':a.median()-b.median(),'U':u,'p':pv,'n_REF':(g.case_type=='Pooled Reference').sum(),'median_norm_log2_REF':g.loc[g.case_type=='Pooled Reference','log2_norm'].median()})
out=pd.DataFrame(outputs);out['BH_FDR']=multipletests(out.p,method='fdr_bh')[1];out=out.sort_values('p')
out.to_csv('/app/analysis/heart_proteomics_results.csv',index=False)
print('\nTTR AND IGKC',out[out.gene.isin(['TTR','IGKC','IGLC1','SERPINA1','SAA1','APOA1'])].to_string(index=False))
print('\nSIGNIFICANT',out[out.BH_FDR<.05].shape)
print(out.head(20).to_string(index=False))
print('\nTTR SAMPLE DIST')
print(df[df.gene=='TTR'].groupby('case_type').log2_norm.describe().to_string())
print('\nSAMPLE AUDIT',df.groupby('case_type').sample_name.nunique().to_dict(),len(cols),len(map2))
json.dump({'number_of_table_columns':len(cols),'mapped':len(map2),'tested_proteins':len(out),'sample_counts':df.groupby('case_type').sample_name.nunique().to_dict()},open('/app/analysis/heart_proteomics_audit.json','w'))
