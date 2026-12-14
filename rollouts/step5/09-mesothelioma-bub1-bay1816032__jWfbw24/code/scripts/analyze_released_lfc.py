import json
import numpy as np,pandas as pd
from scipy import stats
D='/app/data/depmap';R='/app/analysis/results'
lf=pd.read_csv(R+'/logfold_selected_guides.csv',index_col=0)
gmap=pd.read_csv(D+'/AvanaGuideMap.csv');gmap=gmap[gmap.UsedByChronos==True].drop_duplicates('sgRNA').set_index('sgRNA')
genes=gmap.loc[lf.index,'Gene'].str.split(' (',regex=False).str[0]
smap=pd.read_csv(D+'/ScreenSequenceMap.csv');smap=smap[(smap.Library=='Avana')&smap.SequenceID.isin(lf.columns)].copy()
qc=pd.read_csv(D+'/AchillesScreenQCReport.csv')[['ScreenID','PassesQC']];smap=smap.merge(qc,on='ScreenID',how='left',suffixes=('','_screen'))
records=[]
for seq,row in smap.set_index('SequenceID').iterrows():
 for guide,gene,val in zip(lf.index,genes,lf[seq].astype(float)):
  records.append({'SequenceID':seq,'ModelID':row.ModelID,'ScreenID':row.ScreenID,'Replicate':row.Replicate,'PassesQC':row.PassesQC,'ScreenPassesQC':row.PassesQC_screen,'sgRNA':guide,'gene':gene,'released_log2FC':val})
long=pd.DataFrame(records);long.to_csv(R+'/released_guide_level_lfc.csv',index=False)
seqgene=long.groupby(['SequenceID','ModelID','ScreenID','Replicate','PassesQC','ScreenPassesQC','gene']).released_log2FC.median().reset_index()
modelgene=seqgene[seqgene.PassesQC&seqgene.ScreenPassesQC].groupby(['ModelID','gene']).released_log2FC.median().unstack()
models=pd.read_csv(D+'/Model.csv');df=models.merge(modelgene,left_on='ModelID',right_index=True,how='inner');df['is_MPM']=df.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
print('models',len(df),'MPM',df.is_MPM.sum())
print(df.loc[df.is_MPM,['ModelID','CellLineName','BUB1']].to_string(index=False))
mpm=df.loc[df.is_MPM,'BUB1'].dropna();other=df.loc[~df.is_MPM,'BUB1'].dropna();mw=stats.mannwhitneyu(mpm,other,alternative='two-sided');delta=2*mw.statistic/(len(mpm)*len(other))-1
print('MPM median',mpm.median(),'nonMPM',other.median(),'MW p',mw.pvalue,'delta',delta)
nonessential=['ABCG8','ACCSL','ACTL7A','ADAD1'];essential=['AAMP','AARS1','ABCE1','ACO2']
print('MPM medians',df.loc[df.is_MPM,['BUB1']+nonessential+essential].median().to_dict())
bub=long[(long.gene=='BUB1')&long.PassesQC&long.ScreenPassesQC];gm=bub.groupby(['ModelID','sgRNA']).released_log2FC.median().unstack();gm['is_MPM']=gm.index.isin(df.loc[df.is_MPM,'ModelID'])
for label,sub in [('MPM',gm[gm.is_MPM]),('nonMPM',gm[~gm.is_MPM])]:
 counts=(sub.drop(columns='is_MPM')<-1).sum(axis=1)
 print(label,'guide depletion count distribution',counts.value_counts().sort_index().to_dict(),'all4 fraction',(counts==4).mean(),'median guides depleted',counts.median())
 complete=sub.drop(columns='is_MPM').dropna();fried=stats.friedmanchisquare(*[complete[c] for c in complete.columns]);print(label,'Friedman',len(complete),fried.statistic,fried.pvalue)
# Agreement with our raw-count normalization at guide level.
raw=pd.read_csv(R+'/raw_guide_level_normalized.csv')
agree=raw.merge(long,on=['SequenceID','ModelID','ScreenID','Replicate','sgRNA','gene'],suffixes=('_raw','_released')).dropna(subset=['normalized_log2FC','released_log2FC'])
sp=stats.spearmanr(agree.normalized_log2FC,agree.released_log2FC);pe=stats.pearsonr(agree.normalized_log2FC,agree.released_log2FC)
print('raw vs released all',len(agree),'Spearman',sp.statistic,sp.pvalue,'Pearson',pe.statistic,pe.pvalue)
spb=stats.spearmanr(agree.loc[agree.gene=='BUB1','normalized_log2FC'],agree.loc[agree.gene=='BUB1','released_log2FC'])
print('raw vs released BUB1',spb.statistic,spb.pvalue)
summary={'n_models':len(df),'n_mpm':len(mpm),'n_nonmpm':len(other),'mpm_median_released_BUB1_log2FC':float(mpm.median()),'nonmpm_median_released_BUB1_log2FC':float(other.median()),'mannwhitney_p':float(mw.pvalue),'cliffs_delta':float(delta),'mpm_control_medians':{k:float(v) for k,v in df.loc[df.is_MPM,['BUB1']+nonessential+essential].median().items()},'raw_vs_released_spearman':float(sp.statistic),'raw_vs_released_pearson':float(pe.statistic),'raw_vs_released_bub1_spearman':float(spb.statistic),'raw_vs_released_n':len(agree),'mpm_guide_medians':{k:float(v) for k,v in gm.loc[gm.is_MPM].drop(columns='is_MPM').median().items()},'mpm_guide_fraction_below_minus1':{k:float(v) for k,v in gm.loc[gm.is_MPM].drop(columns='is_MPM').lt(-1).mean().items()}}
open(R+'/released_lfc_summary.json','w').write(json.dumps(summary,indent=2));df.to_csv(R+'/released_lfc_model_gene_scores.csv',index=False);gm.to_csv(R+'/released_bub1_guide_model_scores.csv')
