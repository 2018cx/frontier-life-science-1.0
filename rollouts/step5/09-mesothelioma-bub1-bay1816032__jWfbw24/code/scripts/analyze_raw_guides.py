import json
import numpy as np, pandas as pd
from scipy import stats
D='/app/data/depmap'; R='/app/analysis/results'
raw=pd.read_csv(R+'/raw_selected_guides.csv',index_col=0)
gmap=pd.read_csv(D+'/AvanaGuideMap.csv')
gmap=gmap[gmap.UsedByChronos==True].drop_duplicates('sgRNA').set_index('sgRNA')
smap=pd.read_csv(D+'/ScreenSequenceMap.csv')
smap=smap[(smap.Library=='Avana') & smap.SequenceID.isin(raw.columns)].copy()
qc=pd.read_csv(D+'/AchillesScreenQCReport.csv')[['ScreenID','PassesQC','ScreenNotBlacklisted','CanInclude']]
smap=smap.merge(qc,on='ScreenID',how='left',suffixes=('','_screen'))
print('raw shape',raw.shape,'mapped sequences',len(smap),'unique models',smap.ModelID.nunique())
print('sequence QC',smap.PassesQC.value_counts(dropna=False).to_dict(),'screen QC',smap.PassesQC_screen.value_counts(dropna=False).to_dict())
raw=raw.loc[:,smap.SequenceID]
genes=gmap.loc[raw.index,'Gene'].str.split(' (',regex=False).str[0]
nonessential=['ABCG8','ACCSL','ACTL7A','ADAD1']; essential=['AAMP','AARS1','ABCE1','ACO2']
# Long table: one row per sequence x guide.
records=[]
for seq,row in smap.set_index('SequenceID').iterrows():
 pdna_col='pDNA_batch_'+str(row.pDNABatch)
 if pdna_col not in raw.columns: raise ValueError(pdna_col)
 final=raw[seq].astype(float).to_numpy(); pdna=raw[pdna_col].astype(float).to_numpy()
 lfc=np.log2((final+1)/(pdna+1))
 for guide,gene,val,f,p in zip(raw.index,genes,lfc,final,pdna):
  records.append({'SequenceID':seq,'ModelID':row.ModelID,'ScreenID':row.ScreenID,'Replicate':row.Replicate,'pDNABatch':row.pDNABatch,'PassesQC':row.PassesQC,'ScreenPassesQC':row.PassesQC_screen,'sgRNA':guide,'gene':gene,'final_count':f,'pDNA_count':p,'raw_log2FC':val})
long=pd.DataFrame(records)
# Normalize each sequence by the median raw LFC of the 16 nonessential control guides.
norm=long[long.gene.isin(nonessential)].groupby('SequenceID').raw_log2FC.median().rename('nonessential_median_log2FC')
long=long.merge(norm,on='SequenceID',how='left')
long['normalized_log2FC']=long.raw_log2FC-long.nonessential_median_log2FC
long.to_csv(R+'/raw_guide_level_normalized.csv',index=False)
# Gene-level score per sequence, then replicate/model aggregation.
seqgene=long.groupby(['SequenceID','ModelID','ScreenID','Replicate','PassesQC','ScreenPassesQC','gene']).agg(n_guides=('normalized_log2FC','size'),median_log2FC=('normalized_log2FC','median'),mean_log2FC=('normalized_log2FC','mean')).reset_index()
modelgene=seqgene[seqgene.PassesQC & seqgene.ScreenPassesQC].groupby(['ModelID','gene']).agg(n_replicates=('median_log2FC','size'),gene_score=('median_log2FC','median')).reset_index()
wide=modelgene.pivot(index='ModelID',columns='gene',values='gene_score')
models=pd.read_csv(D+'/Model.csv')
df=models.merge(wide,left_on='ModelID',right_index=True,how='inner')
df['is_MPM']=df.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
print('models with raw scores',len(df),'MPM',df.is_MPM.sum())
print(df.loc[df.is_MPM,['ModelID','CellLineName','BUB1']+nonessential+essential].to_string(index=False))
mpm=df.loc[df.is_MPM,'BUB1'].dropna(); other=df.loc[~df.is_MPM,'BUB1'].dropna()
mw=stats.mannwhitneyu(mpm,other,alternative='two-sided'); delta=2*mw.statistic/(len(mpm)*len(other))-1
print('BUB1 raw normalized MPM median',mpm.median(),'nonMPM',other.median(),'MW p',mw.pvalue,'Cliff delta',delta)
print('MPM control medians',df.loc[df.is_MPM,nonessential+essential+['BUB1']].median().to_dict())
# Guide concordance: fraction of MPM models where all four BUB1 guides are depleted by >1 log2.
bub=long[(long.gene=='BUB1') & long.PassesQC & long.ScreenPassesQC]
guide_model=bub.groupby(['ModelID','sgRNA']).normalized_log2FC.median().unstack()
guide_model['is_MPM']=guide_model.index.isin(df.loc[df.is_MPM,'ModelID'])
depletion_distributions={}
for label,sub in [('MPM',guide_model[guide_model.is_MPM]),('nonMPM',guide_model[~guide_model.is_MPM])]:
 concord=(sub.drop(columns='is_MPM')<-1).sum(axis=1)
 depletion_distributions[label]={str(k):int(v) for k,v in concord.value_counts().sort_index().items()}
 print(label,'BUB1 guide depletion counts per model',depletion_distributions[label])
complete=guide_model[guide_model.is_MPM].drop(columns='is_MPM').dropna()
# Compare the four guides within MPM using Friedman test across models with all guides.
fried=stats.friedmanchisquare(*[complete[c] for c in complete.columns])
print('Friedman across four BUB1 guides in MPM n',len(complete),'stat',fried.statistic,'p',fried.pvalue)
summary={'n_models':len(df),'n_mpm':len(mpm),'n_nonmpm':len(other),'mpm_median_raw_normalized_BUB1_log2FC':float(mpm.median()),'nonmpm_median_raw_normalized_BUB1_log2FC':float(other.median()),'mannwhitney_p':float(mw.pvalue),'cliffs_delta':float(delta),'mpm_control_medians':{k:float(v) for k,v in df.loc[df.is_MPM,nonessential+essential+['BUB1']].median().items()},'bub1_guide_depletion_count_distribution':depletion_distributions,'friedman_stat':float(fried.statistic),'friedman_p':float(fried.pvalue),'friedman_n_models':len(complete)}
open(R+'/raw_guide_summary.json','w').write(json.dumps(summary,indent=2))
df.to_csv(R+'/raw_guide_model_gene_scores.csv',index=False)
guide_model.to_csv(R+'/raw_bub1_guide_model_scores.csv')
