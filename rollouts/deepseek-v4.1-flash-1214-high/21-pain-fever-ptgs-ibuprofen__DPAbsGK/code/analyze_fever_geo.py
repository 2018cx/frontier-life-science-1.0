import gzip, pandas as pd, numpy as np, re
from scipy import stats
from parse_geo_matrix import load_matrix, parse_platform, find_probes

# GSE34673: mouse hypothalamus WT/IL6-KO +/- LPS
p='/app/analysis/geo346/GSE34673_matrix.txt.gz'
df,meta=load_matrix(p)
titles=meta['!Sample_title'][0]; src=meta['!Sample_source_name_ch1'][0]
# matrix cols correspond exactly titles
print('GSE34673 shape',df.shape,'samples',len(titles))
# Map mouse Ptgs probe IDs from platform full (loaded once)
pf=parse_platform('/app/analysis/GPL6246_full.txt')
ids={}
for g in ['Ptgs1','Ptgs2']:
 x=find_probes(pf,g); ids[g]=x['ID'].astype(str).tolist(); print(g,ids[g])
# log2 transform if needed; summarize per group (WT_LPS, WT_SAL, KO_LPS, KO_SAL)
groups=[]
for t in titles:
 if 'IL-6 KO LPS' in t: groups.append('KO_LPS')
 elif 'WT LPS' in t: groups.append('WT_LPS')
 elif 'IL-6 KO SALINE' in t: groups.append('KO_SAL')
 elif 'WT SALINE' in t: groups.append('WT_SAL')
 else: groups.append('UNK')
print('groups',pd.Series(groups).value_counts().to_dict())
res={}
for g,probe_ids in ids.items():
 for pid in probe_ids:
  y=df.loc[pid].astype(float)
  vals={k:[float(v) for v,gg in zip(y,groups) if gg==k] for k in ['WT_SAL','WT_LPS','KO_SAL','KO_LPS']}
  # data are already log-scale RMA values
  ly={k:np.array(v) for k,v in vals.items()}
  # group-mean contrasts
  d_wt=np.mean(ly['WT_LPS'])-np.mean(ly['WT_SAL']); d_ko=np.mean(ly['KO_LPS'])-np.mean(ly['KO_SAL'])
  tt=stats.ttest_ind(ly['WT_LPS'],ly['WT_SAL'],equal_var=False)
  tt2=stats.ttest_ind(ly['KO_LPS'],ly['KO_SAL'],equal_var=False)
  print('\n',g,pid,'means', {k:round(float(np.mean(v)),3) for k,v in ly.items()})
  print(' WT LPS vs SAL log2FC %.3f Welch p %.4g; KO LPS vs SAL %.3f p %.4g; WTvsKO_LPS %.3f p %.4g; interaction %.3f p %.4g'%(d_wt,tt.pvalue,d_ko,tt2.pvalue,np.mean(ly['WT_LPS']-ly['KO_LPS']),stats.ttest_ind(ly['WT_LPS'],ly['KO_LPS'],equal_var=False).pvalue,d_wt-d_ko,stats.ttest_ind(d_wt,d_ko,equal_var=False).pvalue))
  res[(g,pid)]={'WT_LPS_vs_WT_SAL_log2FC':d_wt,'WT_p':tt.pvalue,'KO_LPS_vs_KO_SAL_log2FC':d_ko,'KO_p':tt2.pvalue,'interaction_log2FC':d_wt-d_ko,'interaction_p':stats.ttest_ind(d_wt,d_ko,equal_var=False).pvalue}
# write summary
pd.DataFrame([{'gene':k[0],'probe':k[1],**v} for k,v in res.items()]).to_csv('/app/analysis/GSE34673_PTGS_stats.csv',index=False)
