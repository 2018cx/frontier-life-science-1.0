import gzip,sys
sys.path.insert(0,'/app/analysis/scripts')
from load_microarrays import read_matrix
import pandas as pd,numpy as np
from scipy import stats
import statsmodels.api as sm
x,m=read_matrix('/app/data/GSE29652/GSE29652_series_matrix.txt.gz');x=np.log2(x.clip(.1));
m['stage_code']=m['braak stage'].map({'Braak I-II':1,'Braak III-IV':2,'Braak V-VI':3});m['apoe4']=m['apoe status'].eq('APOE e4+').astype(int)
with gzip.open('/app/data/GPL570.annot.gz','rt') as f:
 for l in f:
  if l.startswith('ID\t'):a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
a['probe']=a.ID=newid=a.ID.astype(str).str.strip().str.replace(' ///','_',regex=False)
assert all(m.stage_code.notna());print(m[['title','stage_code','apoe4']]);print('counts',m.stage_code.value_counts().to_dict())
out=[]
for gene in ['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','GRIN1','GRIA1']:
 ps=a[a['Gene symbol'].fillna('').apply(lambda s:gene in s.replace('///',';').replace(',',';').split(';'))].probe
 for p in ps:
  if p not in x.index:continue
  y=x.loc[p].values;X=sm.add_constant(m[['stage_code','apoe4']]);fit=sm.OLS(y,X).fit()
  rec={'gene':gene,'probe':p,'n':len(y),'adjusted_beta':fit.params.stage_code,'adjusted_p':fit.pvalues.stage_code,'ci_low':fit.conf_int().loc['stage_code',0],'ci_high':fit.conf_int().loc['stage_code,1'] if False else fit.conf_int().loc['stage_code',1],'simple_beta':sm.OLS(y,X[['const','stage_code']]).fit().params.stage_code,'simple_p':sm.OLS(y,X[['const','stage_code']]).fit().pvalues.stage_code,'rho_gfap':stats.spearmanr(x.loc['203540_at'],y).statistic,'rho_gfap_p':stats.spearmanr(x.loc['203540_at'],y).pvalue}
  for k in [1,2,3]:rec['Braak'+str(k)+'_log2mean']=y[m.stage_code.to_numpy()==k].mean()
  out.append(rec)
r=pd.DataFrame(out);r.to_csv('/app/analysis/outputs/GSE29652_final.tsv',sep='\t',index=False)
with pd.option_context('display.max_rows',100):print(r.to_string(index=False))
x.loc[r.probe].to_csv('/app/analysis/outputs/GSE29652_target_expression.tsv',sep='\t');m.to_csv('/app/analysis/outputs/GSE29652_samples.tsv',sep='\t')
# Pharmacological inference must not rest on presumed probes. Report dominant simple-model GLS probe and correlations not selected on direction.
g=r[r.gene=='GLS'].sort_values('simple_p');dominant=x.loc[g.map(lambda z:z) if False else [p for p in g.probe]].max(axis=1);print('median across all GLS probes each donor weighted not used as primary',np.corrcoef(m.stage_code,x.loc[g.probe].mean(axis=0))[0,1])
np.savez('/app/analysis/outputs/GSE29652_de_log2.npz',values=x.values.astype('float32'),genes=x.index.to_numpy(),accessions=x.columns.to_numpy())
