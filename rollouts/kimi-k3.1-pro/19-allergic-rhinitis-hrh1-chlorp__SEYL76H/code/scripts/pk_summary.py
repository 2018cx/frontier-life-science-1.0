import pandas as pd,numpy as np
f='/app/data/pk/HULAFE_PK_8h.xlsx'
d=pd.read_excel(f,sheet_name='DataSheet Exp2')
cols=[c for c in d.columns if isinstance(c,str) and 'CHLORPHENIRAMINE plasma' in c]
res=d[['patient id']+cols].copy(); res.columns=['patient_id','pre','post1','post2']
print(res.to_string(index=False))
print('n rows',len(res),'baseline zeros',int((res.pre==0).sum()),'positive pre',int((res.pre>0).sum()))
for c in ['post1','post2']:
 print(c,'positive',int((res[c]>0).sum()),'median',res[c].median(),'min positive',res.loc[res[c]>0,c].min(),'max',res[c].max(),'geometric mean positive',np.exp(np.log(res.loc[res[c]>0,c]).mean()))
print('within-person rise over predose baseline, both',int(((res.post1>res.pre)&(res.post2>res.pre)).sum()))
print('no absolute units or numeric time supplied in workbook; do not transform to molarity')
res.to_csv('/app/analysis/outputs/hulafe_chlorphenamine_parent.csv',index=False)
