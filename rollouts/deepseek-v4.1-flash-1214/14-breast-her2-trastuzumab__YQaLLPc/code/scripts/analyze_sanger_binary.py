import pandas as pd,numpy as np
from scipy.stats import fisher_exact
p='/app/analysis/raw/project_score_binary.tsv';d=pd.read_csv(p,sep='\t',low_memory=False);print(d.shape,d.columns[:6].tolist())
# first column is gene names; duplicates in header auto-renamed, use raw header alignment instead
with open(p) as f:
 h=f.readline().rstrip('\n').split('\t'); gene=[]; rows=[]
 for line in f:
  z=line.rstrip('\n').split('\t')
  if z[1] in ('EGFR','ERBB2','ERBB3','ERBB4','KRAS','MYC','RPL5','PSMB5','VIM'):
   rows.append(z)
print('genes found',[z[0] for z in rows])
# header labels: model_name/model_id/source then platform columns
samples=[]
for i in range(3,len(h)):
 samples.append({'col':i,'name':h[i],'model_id':None,'source':None})
# metadata are first columns, aligned positions
meta_rows={}
with open(p) as f:
 for _ in range(3): line=f.readline().rstrip('\n').split('\t');meta_rows[line[0]]=line
for s in samples:s['model_id']=meta_rows['model_id'][s['col']];s['source']=meta_rows['source'][s['col']]
# expression and breast classification
ex=pd.read_csv('/app/analysis/derived/ccle_breast_her2.tsv',sep='\t');m=pd.read_csv('/app/analysis/raw/model_list_latest.csv',dtype=str)
from sklearn.mixture import GaussianMixture
v=np.log2(ex.iloc[:,1]+1).to_numpy().reshape(-1,1);gm=GaussianMixture(2,random_state=0,n_init=20).fit(v);hi=gm.means_.ravel().argmax();ex['rna_high']=gm.predict(v)==hi
highids=set(m.loc[m.CCLE_ID.isin(ex.loc[ex.rna_high,'CCLE_ID']), 'model_id'])
lowids=set(m.loc[m.CCLE_ID.isin(ex.loc[~ex.rna_high,'CCLE_ID']), 'model_id'])
for z in rows:
 vals=[]
 for s,vv in zip(samples,z[3:]):
  if s['model_id'] in highids|lowids:
   try:x=int(float(vv))
   except:x=np.nan
   vals.append({'model_id':s['model_id'],'name':s['name'],'source':s['source'],'rna_high':s['model_id'] in highids,'dep':x})
 df=pd.DataFrame(vals).dropna(subset=['dep'])
 print('\n',z[1],'n',len(df),'high/low records',df.rna_high.value_counts().to_dict(),'dependencies high/low rate',df.groupby('rna_high').dep.mean().to_dict())
 ct=pd.crosstab(df.rna_high,df.dep).reindex(index=[False,True],columns=[0,1],fill_value=0);print(ct);print('fisher greater',fisher_exact([[int(ct.loc[True,1]),int(ct.loc[True,0])],[int(ct.loc[False,1]),int(ct.loc[False,0])]],alternative='greater'))
 if z[1]=='ERBB2':df.to_csv('/app/analysis/derived/sanger_binary_erbb2_breast.tsv',sep='\t',index=False)
