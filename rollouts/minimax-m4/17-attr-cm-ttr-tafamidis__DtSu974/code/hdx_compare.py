import pandas as pd,numpy as np
from scipy import stats
h=pd.read_csv('/app/analysis/tables/hdx_long.tsv',sep='\t')
h=h[h.conf.isin(['High','Medium'])].copy()
# average technical replicates per peptide/state/time
key=['variant','state','start','end','sequence','charge','time']
a=h.groupby(key,as_index=False).agg(D=('D','mean'),pctD=('pctD','mean'),nrep=('D','count'),maxD=('maxD','first'),score=('score','mean'))
a.to_csv('/app/analysis/tables/hdx_peptide_state_time.tsv',sep='\t',index=False)
# state maps
maps={'WT':{'TTR_WT':'unbound','TTR_WT_Tol':'tolcapone','TTR_M23':'M23'},'V30M':{'TTR_V30M':'unbound','V30M+Tolcopone':'tolcapone','V30M+M23':'M23'},'V122I':{'Protein State 1':'unbound','Protein State 2':'tolcapone','Protein State 3':'M23'}}
a['condition']=[maps[v][s] for v,s in zip(a.variant,a.state)]
# ligand vs unbound paired by peptide/time
rows=[]
for var in ['WT','V30M','V122I']:
 for lig in ['tolcapone','M23']:
  x=a[(a.variant==var)&(a.condition==lig)].merge(a[(a.variant==var)&(a.condition=='unbound')],on=['start','end','sequence','charge','time'],suffixes=('_lig','_un'))
  x['dD']=x.D_lig-x.D_un; x['dpct']=x.pctD_lig-x.pctD_un
  for t,g in x.groupby('time'):
   rows.append({'variant':var,'ligand':lig,'time':t,'n_peptides':len(g),'median_dD':g.dD.median(),'mean_dD':g.dD.mean(),'median_dpct':g.dpct.median(),'mean_dpct':g.dpct.mean(),'n_protected_dpct_lt_-2':(g.dpct<-2).sum(),'n_exposed_dpct_gt_2':(g.dpct>2).sum(),'wilcoxon_p':stats.wilcoxon(g.dpct).pvalue if len(g)>5 else np.nan})
  # overall
  rows.append({'variant':var,'ligand':lig,'time':'all','n_peptides':len(x),'median_dD':x.dD.median(),'mean_dD':x.dD.mean(),'median_dpct':x.dpct.median(),'mean_dpct':x.dpct.mean(),'n_protected_dpct_lt_-2':(x.dpct<-2).sum(),'n_exposed_dpct_gt_2':(x.dpct>2).sum(),'wilcoxon_p':stats.wilcoxon(x.dpct).pvalue if len(x)>5 else np.nan})
res=pd.DataFrame(rows);res.to_csv('/app/analysis/tables/hdx_ligand_vs_unbound.tsv',sep='\t',index=False);print(res.to_string(index=False))
# mutant vs WT unbound, shared peptides
rows=[]
for var in ['V30M','V122I']:
 x=a[(a.variant==var)&(a.condition=='unbound')].merge(a[(a.variant=='WT')&(a.condition=='unbound')],on=['start','end','sequence','charge','time'],suffixes=('_mut','_wt'))
 x['dD']=x.D_mut-x.D_wt;x['dpct']=x.pctD_mut-x.pctD_wt
 for t,g in x.groupby('time'):
  rows.append({'mutant':var,'time':t,'n_peptides':len(g),'median_dD':g.dD.median(),'mean_dD':g.dD.mean(),'median_dpct':g.dpct.median(),'mean_dpct':g.dpct.mean(),'n_more_exposed_dpct_gt_2':(g.dpct>2).sum(),'n_more_protected_dpct_lt_-2':(g.dpct<-2).sum(),'wilcoxon_p':stats.wilcoxon(g.dpct).pvalue if len(g)>5 else np.nan})
 rows.append({'mutant':var,'time':'all','n_peptides':len(x),'median_dD':x.dD.median(),'mean_dD':x.dD.mean(),'median_dpct':x.dpct.median(),'mean_dpct':x.dpct.mean(),'n_more_exposed_dpct_gt_2':(x.dpct>2).sum(),'n_more_protected_dpct_lt_-2':(x.dpct<-2).sum(),'wilcoxon_p':stats.wilcoxon(x.dpct).pvalue if len(x)>5 else np.nan})
r2=pd.DataFrame(rows);r2.to_csv('/app/analysis/tables/hdx_mutant_vs_wt_unbound.tsv',sep='\t',index=False);print('\nMUTANT\n',r2.to_string(index=False))
