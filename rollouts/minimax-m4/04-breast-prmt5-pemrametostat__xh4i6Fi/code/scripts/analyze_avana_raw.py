import csv, json, os
import numpy as np,pandas as pd
from scipy import stats
D='/app/data/depmap/'
master=pd.read_pickle('/app/analysis/results/depmap_master.pkl')
seq=pd.read_csv(D+'ScreenSequenceMap.csv',low_memory=False)
seq=seq[(seq.Library=='Avana')&(seq.PassesQC==True)&(seq.ExcludeFromCRISPRCombined==False)]
breast_ids=set(master[master.is_cancer_breast].ModelID)
seq=seq[seq.ModelID.isin(breast_ids)].copy()
guide=pd.read_csv(D+'AvanaGuideMap.csv',low_memory=False)
ess=set(pd.read_csv(D+'AchillesCommonEssentialControls.csv').Gene.dropna())
non=set(pd.read_csv(D+'AchillesNonessentialControls.csv').Gene.dropna())
valid=guide[(guide.UsedByChronos==True)&guide.DropReason.isna()]
sel=valid[valid.Gene.isin(ess|non)|valid.Gene.eq('PRMT5 (10419)')].copy()
sel['class']=np.where(sel.Gene.eq('PRMT5 (10419)'),'PRMT5',np.where(sel.Gene.isin(ess),'essential','nonessential'))
wanted=set(sel.sgRNA)
print('breast models',len(breast_ids),'Avana QC sequences',len(seq),'models',seq.ModelID.nunique(),'guides',len(sel),sel['class'].value_counts().to_dict())
raw=f'{D}AvanaRawReadcounts.csv'
with open(raw,newline='') as fh:
 header=next(csv.reader([fh.readline()]))
# header was parsed from its own line
col={name:i for i,name in enumerate(header)}
seq['pDNA_column']='pDNA_batch_'+seq.pDNABatch.astype(str)
missing=[s for s in seq.SequenceID if s not in col]
print('missing sequence columns',len(missing),missing[:5])
seq=seq[~seq.SequenceID.isin(missing)].copy()
wanted_cols=list(seq.SequenceID)+sorted(set(seq.pDNA_column))
records={}
with open(raw,newline='') as fh:
 fh.readline()
 for line in fh:
  g=line.split(',',1)[0]
  if g not in wanted: continue
  row=next(csv.reader([line]))
  records[g]={c:(float(row[col[c]]) if row[col[c]] not in ('', 'NA') else np.nan) for c in wanted_cols}
counts=pd.DataFrame.from_dict(records,orient='index')[wanted_cols]
counts.to_csv('/app/analysis/results/avana_breast_selected_raw_counts.csv')
# per-sequence normalized guide effects
effects={}
for _,r in seq.iterrows():
 s=r.SequenceID;p=r.pDNA_column
 lfc=np.log2(counts[s]+1)-np.log2(counts[p]+1)
 lfc=lfc-lfc[sel.set_index('sgRNA').loc[counts.index,'class'].eq('nonessential').to_numpy()].median()
 med_ess=lfc[sel.set_index('sgRNA').loc[counts.index,'class'].eq('essential').to_numpy()].median()
 score=lfc/(-med_ess)
 effects[s]=score
eff=pd.DataFrame(effects)
eff.to_csv('/app/analysis/results/avana_breast_raw_guide_effects.csv')
meta=sel.set_index('sgRNA')[['Gene','class']]
pr=eff.loc[meta.index[meta['class']=='PRMT5']].T
pr.columns=[f'guide{i+1}' for i in range(pr.shape[1])]
guide_cols=list(pr.columns)
pr['PRMT5_raw_median']=pr[guide_cols].median(axis=1)
pr=pr.reset_index().rename(columns={'index':'SequenceID'})
pr=pr.merge(seq[['SequenceID','ModelID','Replicate','pDNABatch']],on='SequenceID',how='left')
agg={'PRMT5_raw_median':('PRMT5_raw_median','median'),'n_sequences':('SequenceID','size'),'n_replicates':('Replicate','nunique')}
for c in guide_cols: agg[c]=(c,'median')
model=pr.groupby('ModelID').agg(**agg).reset_index()
model.to_csv('/app/analysis/results/avana_breast_prmt5_raw_model_summary.csv',index=False)
# control separation
ctrl=[]
for s in eff.columns:
 x=eff[s];cl=meta.loc[x.index,'class']
 ctrl.append({'SequenceID':s,'essential_median':x[cl=='essential'].median(),'nonessential_median':x[cl=='nonessential'].median(),'PRMT5_median':x[cl=='PRMT5'].median()})
ctrl=pd.DataFrame(ctrl)
print('control medians',ctrl[['essential_median','nonessential_median','PRMT5_median']].describe().to_string())
print('guide correlation matrix across sequences')
print(pr[guide_cols].corr(method='pearson').to_string())
print(pr[guide_cols].corr(method='spearman').to_string())
print('PRMT5 guide medians',pr[guide_cols+['PRMT5_raw_median']].describe().to_string())
z=master.merge(model,on='ModelID',how='inner')
print('models with raw and Chronos',len(z),'Pearson',stats.pearsonr(z.PRMT5_raw_median,z.PRMT5_gene_effect),'Spearman',stats.spearmanr(z.PRMT5_raw_median,z.PRMT5_gene_effect))
print('raw by ER label')
print(z.groupby('ER_label')['PRMT5_raw_median'].agg(['count','mean','median']).to_string())
print('strict RB')
print(z.groupby('RB1_strict_genetic')['PRMT5_raw_median'].agg(['count','mean','median']).to_string())
