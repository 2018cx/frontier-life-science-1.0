#!/usr/bin/env python3
import pandas as pd, json, re, sys
p=sys.argv[1]; out=sys.argv[2]
d=pd.read_csv(p,low_memory=False)
x=d[d.PUBCHEM_CID.eq(2083)].copy()
rows=[]
for _,r in x.iterrows():
    for c in x.columns:
        v=r[c]
        if pd.notna(v) and c not in x.columns[:8]:
            rows.append({'result_tag':r.PUBCHEM_RESULT_TAG,'sid':r.PUBCHEM_SID,'column':c,'value':v})
pd.DataFrame(rows).to_csv(out,index=False)
print('rows',len(x),'non-null detail fields',len(rows))
for _,r in x.iterrows():
    print('SID',r.PUBCHEM_SID,'outcome',r.PUBCHEM_ACTIVITY_OUTCOME,'score',r.PUBCHEM_ACTIVITY_SCORE)
    for c in x.columns:
        if any(k in c for k in ['Phenotype','Potency','Efficacy','Fit_LogAC50','Fit_HillSlope','Fit_R2','Fit_Infinite','Fit_Zero','Max_Response','CurveClass','Curve_Description']) and pd.notna(r[c]):
            print(' ',c,'=',r[c])
