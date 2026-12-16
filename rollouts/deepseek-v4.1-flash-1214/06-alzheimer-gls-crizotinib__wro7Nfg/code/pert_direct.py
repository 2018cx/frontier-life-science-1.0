import pandas as pd, numpy as np, json
from scipy import stats
out={}
# A549 custom BrainArray IDs are Entrez IDs
df=pd.read_csv('/app/analysis/GSE189047_matrix.gz',sep='\t',comment='!',skip_blank_lines=True,index_col=0)
veh=[f'GSM56938{i}' for i in range(19,23)]; cri=[f'GSM56938{i}' for i in range(27,31)]
for id_,name in [('2744_at','GLS'),('27165_at','GLS2'),('2670_at','GFAP'),('6506_at','SLC1A2'),('57030_at','SLC17A7')]:
 x=df.loc[id_,veh].astype(float); y=df.loc[id_,cri].astype(float)
 d=y.mean()-x.mean(); se=np.sqrt(x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y)); t=d/se
 out[f'GSE189047_{name}']={'vehicle_mean':x.mean(),'crizotinib_mean':y.mean(),'difference':d,'t':t,'df_welch':stats.ttest_ind(y,x,equal_var=False).df,'p':2*stats.t.sf(abs(t),stats.ttest_ind(y,x,equal_var=False).df),'ci95':[d-stats.t.ppf(.975,stats.ttest_ind(y,x,equal_var=False).df)*se,d+stats.t.ppf(.975,stats.ttest_ind(y,x,equal_var=False).df)*se],'vehicle':x.tolist(),'crizotinib':y.tolist()}
# GBM14
d=pd.read_csv('/app/analysis/GSE134676_matrix.gz',sep='\t',comment='!',skip_blank_lines=True,index_col=0)
x=d.loc['2744_at',['GSM3963264','GSM3963265']].astype(float); y=d.loc['2744_at',['GSM3963266','GSM3963267']].astype(float)
diff=y.mean()-x.mean(); se=np.sqrt(x.var(ddof=1)/2+y.var(ddof=1)/2); t=diff/se; dfw=stats.ttest_ind(y,x,equal_var=False).df
out['GSE134676_GLS']={'control_mean':x.mean(),'crizotinib_mean':y.mean(),'difference':diff,'t':t,'df_welch':dfw,'p':2*stats.t.sf(abs(t),dfw),'ci95':[diff-stats.t.ppf(.975,dfw)*se,diff+stats.t.ppf(.975,dfw)*se],'control':x.tolist(),'crizotinib':y.tolist()}
print(json.dumps(out,indent=2))
