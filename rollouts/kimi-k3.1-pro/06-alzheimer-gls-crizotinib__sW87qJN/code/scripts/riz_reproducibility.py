import sys,gzip
sys.path.insert(0,'/app/analysis/scripts')
from load_microarrays import read_matrix
from scipy import stats
import pandas as pd,numpy as np
out=[]
for acc in ['GSE59340','GSE59342']:
 x,m=read_matrix('/app/data/'+acc+'/'+acc+'_series_matrix.txt.gz');x=np.log2(x.clip(.1));mm=pd.DataFrame();mm['title']=m.title;mm['treat']=m.title.str.extract(r'_(Crizotinib|Ciclopirox|CONTROL)_')[0].fillna('CONTROL');mm['time']=m.title.str.extract(r'(8h|24h)')[0].fillna('8h')
 y=x.loc['ILMN_2188722'];tr=(mm.treat=='Crizotinib')&(mm.time=='8h');ct=(mm.treat=='CONTROL')&(mm.time=='8h')
 r=stats.ttest_ind(y[tr],y[ct],equal_var=False)
 vals=pd.DataFrame({'effect':y[tr].mean()-y[ct].mean(),'Welch_t':r.statistic,'raw_p':r.pvalue,'n_trt':tr.sum(),'n_ctrl':ct.sum(),'series':acc},index=[0])
 treated=mm.title[tr].to_list();ctrl=mm.title[ct].to_list()
 print(acc,'GLS',vals.to_string(index=False),'treatment',treated,'controls',ctrl,flush=True)
 out.append(vals)
 assert abs(vals.effect.iloc[0]-pd.read_csv('/app/analysis/outputs/'+acc+'_crizotinib_times_logFC.csv',index_col=0).loc['ILMN_2188722','logFC8h'])<1e-8
