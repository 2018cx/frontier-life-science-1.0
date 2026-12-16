import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
x=pd.read_csv('/app/analysis/GSE104782/cell_scores_expression.csv.gz',index_col=0)
rows=[]
for p,d in x.groupby('patient'):
 r1,p1=stats.spearmanr(d.CTSS,d.catabolic);r2,p2=stats.spearmanr(d.CTSS,d.homeostatic)
 qcut=d.catabolic.rank(pct=True,method='first')
 hi=d[qcut>.75];lo=d[qcut<=.25]
 rows.append({'patient':p,'n':len(d),'rho_CTSS_catabolic':r1,'p_catabolic':p1,'rho_CTSS_homeostatic':r2,'p_homeostatic':p2,'CTSS_high_catabolic_mean':hi.CTSS.mean(),'CTSS_low_catabolic_mean':lo.CTSS.mean(),'delta_high_low':hi.CTSS.mean()-lo.CTSS.mean(),'detection_high':(hi.CTSS>0).mean(),'detection_low':(lo.CTSS>0).mean()})
r=pd.DataFrame(rows).set_index('patient');r.to_csv('/app/analysis/GSE104782/patient_sensitivity.csv')
print(r.round(4).to_string())
print('MEDIANS',r.median(numeric_only=True).to_dict())
print('positive rho catabolic',int((r.rho_CTSS_catabolic>0).sum()),'of',len(r),'positive homeostatic',int((r.rho_CTSS_homeostatic>0).sum()))
# Cluster-vs-rest deltas are calculated separately in every patient.
deltas=[]
for clust in sorted(x.leiden.unique()):
 for p,d in x.groupby('patient'):
  a=d[d.leiden==clust];b=d[d.leiden!=clust]
  if len(a)>=3 and len(b)>=3:
   deltas.append({'cluster':clust,'patient':p,'n_cluster':len(a),'mean_delta':a.CTSS.mean()-b.CTSS.mean(),'detection_delta':(a.CTSS>0).mean()-(b.CTSS>0).mean()})
de=pd.DataFrame(deltas);de.to_csv('/app/analysis/GSE104782/cluster_patient_deltas.csv',index=False)
s=de.groupby('cluster').agg(patients=('patient','nunique'),median_mean_delta=('mean_delta','median'),patients_positive_mean=('mean_delta',lambda z:int((z>0).sum())),median_detection_delta=('detection_delta','median'),patients_positive_detection=('detection_delta',lambda z:int((z>0).sum())))
s.to_csv('/app/analysis/GSE104782/cluster_patient_delta_summary.csv');print('CLUSTER DELTAS\n',s.round(4).to_string())
