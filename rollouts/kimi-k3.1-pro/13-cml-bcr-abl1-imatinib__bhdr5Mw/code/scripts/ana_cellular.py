import pandas as pd,numpy as np,requests,re
from scipy.stats import mannwhitneyu,ttest_ind
from statsmodels.stats.multitest import multipletests
s=pd.read_csv('analysis/data/GSE10283_series_matrix.txt.gz',sep='\t',compression='gzip',comment='!',quotechar='"')
# Exclude universal reference-channel slots (32) from the row's second channel data; this table is log2 ratio of Cy5 channel to ref.
samples=pd.DataFrame({'orig':[c for c in s.columns if c.startswith('GSM')]})
samples['line']=samples.orig.map(lambda c:c)
# Parse titles directly from matrix metadata.
import gzip,csv
meta=[]
with gzip.open('analysis/data/GSE10283_series_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!Sample_title'):
   titles=[x.strip('"') for x in next(csv.reader([line],delimiter='\t'))[1:]]
  elif line.startswith('!Sample_geo_accession'):
   ids=[x.strip('"') for x in next(csv.reader([line],delimiter='\t'))[1:]]
  if line.startswith('!series_matrix_table_begin'):break
samples=pd.DataFrame({'orig':ids,'title':titles})
print('SAMPLE_COLUMNS_IN_MATRIX',samples.to_string(index=False))
print('MATRIX',s.shape,'ID_START',s.ID_REF.head().tolist())
# Use valid 40 samples present both in metadata and matrix. The 72 platform metadata entries mix sample & reference columns;
# numerical table only includes applicable channel profiles.
print('N_NUMERIC_SAMPLE',len([c for c in s.columns if c!='ID_REF']))
print('METADATA_1ST63')
for i,row in samples.head(64).iterrows(): print(i,row.orig,row.title)
print('TABLE_COLUMN_LAST',list(s.columns)[-12:])
print('NAN_COLUMN',s.columns[s.isna().any()].tolist())
# preserve only expected treatment records with a corresponding data column.
samples['group']=np.where(samples.title.str.split('_').str[0].isin(['K562','KU812','JK1','LAMA84','Meg01']),'Ph+','Ph−')
samples['treatment']=np.where(samples.title.str.contains(r'\+IM'),'imatinib','untreated')
samples['rep']=samples.title.str.extract(r'(technical replicate [12])')[0].fillna('single')
samples['hours']=samples.title.str.extract(r'_([0-9]+)h')[0]
samples['line']=samples.title.str.split('_').str[0]
print('GROUPING',samples.groupby(['group','line','treatment','rep'],dropna=False).size())
# Pair channel replicates within line/time (average dye swaps), then do drug-time difference each line.
obs=[]
for (line,h,rep),gr in samples.groupby(['line','hours','rep']):
 if set(gr.treatment)=={'imatinib','untreated'} and len(gr)==2:
  gr0=gr[gr.treatment=='untreated'].iloc[0];gr1=gr[gr.treatment=='imatinib'].iloc[0]
  for z,val in s.set_index('ID_REF').iterrows():
   # no need loops heavy repeated but this is done vectorized below
   pass
# aggregate columns into technical-replicate adjusted per gene treatment effect.
cols=samples.orig.tolist();base=s.set_index('ID_REF')[cols]
tech=[];rep_deltas=[]
for (line,rep),gr in samples.groupby(['line','rep']):
 for hin in ['3','12']:
  u=gr[(gr.hours==hin)&(gr.treatment=='untreated')].orig
  u=gr[(gr.hours==hin)&(gr.treatment=='imatinib')].orig
  if len(u) and len(t):
   d=(base[u[0]]-base[t[0]]);d.name=f'{line}|{rep}|{hin}';rep_deltas.append(d)
# vectorized per h technical averaging
rr=pd.concat(rep_deltas,axis=1)
print('PAIR_DELTAS_COLUMNS',list(rr.columns))
groups=[]
for (line,rep,h) in list(pd.Series(rr.columns).str.split('|',expand=True).itertuples(index=False,name=None)):
 pass
lines=samples[['line','group']].drop_duplicates();gcode=dict(samples[['line','group']].values)
delta=pd.DataFrame({'ID_REF':s.ID_REF})
for line,g in samples.groupby('line'):
 line_delta=rr.loc[:,[c for c in rr.columns if c.startswith(line+'|')]].mean(axis=1)
 delta[line]=line_delta
meta_lines=samples[['line','group']].drop_duplicates().set_index('line')
delta=delta.set_index('ID_REF')
# Ph+ vs Ph- per-gene effect interaction with identity permutation of class labels at cell-line level, not technical array replicates.
nperm=10000;rng=np.random.default_rng(1121)
pidx=list(meta_lines.index[meta_lines['group']=='Ph+']);nidx=list(meta_lines.index[meta_lines['group']=='Ph−'])
diff=(delta[pidx].mean(axis=1)-delta[nidx].mean(axis=1)).to_numpy();pall=meta_lines.groupby('group').size().to_dict();labels=np.array([1 if x in pidx else 0 for x in delta.columns]);Xp=delta.to_numpy()
print('OBSERVED_EFFECT CONTRASTS',[(x,delta[x].mean()) for x in delta.columns],flush=True)
nulls=np.empty((len(delta),nperm),dtype=np.float32)
for i in range(nperm):
 v=rng.permutation(labels).astype(bool);v2=~v
 nulls[:,i]=Xp[:,v].mean(axis=1)-Xp[:,v2].mean(axis=1)
pvals=(np.abs(nulls)>=np.abs(diff[:,None])).sum(axis=1)+1;pvals/=(nperm+1)
fdr=multipletests(pvals,method='fdr_bh')[1]
res=pd.DataFrame({'ID_REF':delta.index,'phplus_minus_phminus_mean_log2':diff,'permutation_p':pvals,'permutation_fdr':fdr}).sort_values('permutation_fdr')
print('TOP_INTERACTION',res.head(35).to_string(index=False))
print('INTERACTION_SIGNIF_FDR001',int((res.permutation_fdr<.01).sum()),'FDR005',int((res.permutation_fdr<.05).sum()))
res.to_csv('analysis/data/GSE10283_drug_fusion_interaction.csv',index=False)
delta.to_csv('analysis/data/GSE10283_mean_drug_deltas_by_line.csv')
samples.to_csv('analysis/data/GSE10283_samples_inferred.csv',index=False)
# annotate representative response using cDNA ReporterID exact names and RT-qPCR-like transcript readout.
lines=[]
tab=open('analysis/data/GPL4861.soft').read().splitlines();start=next(i for i,x in enumerate(tab) if x.startswith('ID\t'));end=next(i for i,x in enumerate(tab[start+1:],start+1) if x.startswith('!platform_table_end'))
annot=pd.read_csv('\n'.join(tab[start:end]).splitlines(),sep='\t',dtype=str,lineterminator='\n') if False else None
import io
annot=pd.read_csv(io.StringIO('\n'.join(tab[start:end])),sep='\t',dtype=str,on_bad_lines='skip').set_index('ID')
annot.index=annot.index.astype(str);print('ANNOT',annot.shape,annot.columns)
res2=res.set_index('ID_REF').join(annot);res2.to_csv('analysis/data/GSE10283_annotated_interaction.csv')
print('ANNOTATED_TOP',res2[['phplus_minus_phminus_mean_log2','permutation_fdr','ReporterID','TYPE']].head(30).to_string())
print('TARGET_ROW_COUNTS',res2[res2.ReporterID.astype(str).str.contains('ABL|BCR',case=False,na=False)].to_string())
