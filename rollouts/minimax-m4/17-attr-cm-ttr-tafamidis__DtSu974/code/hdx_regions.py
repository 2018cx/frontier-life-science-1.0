import pandas as pd,numpy as np
from scipy import stats
h=pd.read_csv('/app/analysis/tables/hdx_peptide_state_time.tsv',sep='\t')
pos=pd.read_csv('/app/analysis/tables/struct_position_metrics_3TCT.tsv',sep='\t')
# classify peptide by overlap with ligand-contact or interface positions
pos['pocket']=pos.dist_ligand<5; pos['interface']=pos.dist_other_chain<5
pocket=set(pos.loc[pos.pocket,'pos']); inter=set(pos.loc[pos.interface,'pos'])
def cls(row):
 ps=set(range(int(row.start),int(row.end)+1)); return pd.Series({'pocket':bool(ps&pocket),'interface':bool(ps&inter)})
h=pd.concat([h,h.apply(cls,axis=1)],axis=1)
maps={'WT':{'TTR_WT':'unbound','TTR_WT_Tol':'tolcapone','TTR_M23':'M23'},'V30M':{'TTR_V30M':'unbound','V30M+Tolcopone':'tolcapone','V30M+M23':'M23'},'V122I':{'Protein State 1':'unbound','Protein State 2':'tolcapone','Protein State 3':'M23'}}
h['condition']=[maps[v][s] for v,s in zip(h.variant,h.state)]
rows=[]
for var in ['WT','V30M','V122I']:
 for lig in ['tolcapone','M23']:
  x=h[(h.variant==var)&(h.condition==lig)].merge(h[(h.variant==var)&(h.condition=='unbound')],on=['start','end','sequence','charge','time','pocket','interface'],suffixes=('_lig','_un'))
  x['dpct']=x.pctD_lig-x.pctD_un
  for region,g in x.groupby(['pocket','interface']):
   rows.append({'variant':var,'ligand':lig,'pocket':region[0],'interface':region[1],'n':len(g),'median_dpct':g.dpct.median(),'mean_dpct':g.dpct.mean(),'n_protected':(g.dpct<-2).sum(),'n_exposed':(g.dpct>2).sum(),'wilcoxon_p':stats.wilcoxon(g.dpct).pvalue if len(g)>5 else np.nan})
r=pd.DataFrame(rows);r.to_csv('/app/analysis/tables/hdx_region_ligand_effects.tsv',sep='\t',index=False);print(r.to_string(index=False))
