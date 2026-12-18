from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
D=Path('/app/data');A=Path('/app/analysis')
guides=pd.read_csv(D/'depmap_AvanaGuideMap.csv')
seq=pd.read_csv(D/'depmap_ScreenSequenceMap_actual.csv')
models=pd.read_csv(D/'depmap_Model.csv',usecols=['ModelID','PatientID','CellLineName','OncotreePrimaryDisease'])
pos=set(pd.read_csv(A/'v600e_model_ids.csv').ModelID)
essential=set(pd.read_csv(D/'depmap_AchillesCommonEssentialControls.csv').Gene)
nonessential=set(pd.read_csv(D/'depmap_AchillesNonessentialControls.csv').Gene)
br=guides[guides.Gene.eq('BRAF (673)') & guides.UsedByChronos].sgRNA.tolist()
seq=seq[seq.Library.eq('Avana')].copy()
terminal=seq[seq.ModelID.ne('pDNA') & seq.PassesQC & ~seq.ExcludeFromCRISPRCombined].merge(models,on='ModelID')
terminal['V600E']=terminal.ModelID.isin(pos);terminal['Melanoma']=terminal.OncotreePrimaryDisease.eq('Melanoma')
print('BRaf guide sequences',br)
print('Avana map',terminal.shape,'melanoma models',terminal[terminal.Melanoma].ModelID.nunique(),'separate screens',terminal[terminal.Melanoma].ScreenID.nunique(),'sequences',terminal[terminal.Melanoma].SequenceID.nunique())
print('Missing controls in guide map essential',essential-set(guides.Gene),'nonessential',nonessential-set(guides.Gene))
print('Melanoma sequences\n',terminal[terminal.Melanoma][['SequenceID','ModelID','CellLineName','V600E','ScreenID','pDNABatch','Days','Replicate']].to_string(index=False))
print('Guide sets\n',guides[guides.Gene.eq('BRAF (673)')].to_string(index=False))
ref=guides[guides.Gene.isin(essential|nonessential) & (guides.nAlignments==1)]
br_ref=guides[guides.sgRNA.isin(br)]
raw=str(D/'depmap_AvanaRawReadcounts.csv');header=pd.read_csv(raw,nrows=0)
ids=['pDNA_batch_'+b for b in seq.pDNABatch.dropna().unique()]
ids += [i for i in terminal.SequenceID if i in header.columns]
assert all(c in header.columns for c in ids), set(ids)-set(header.columns)
use=[header.columns[0]]+ids
rawcounts=pd.read_csv(raw,usecols=use,index_col=False)
rawcounts=rawcounts.rename(columns={rawcounts.columns[0]:'sgRNA'})
assert rawcounts.sgRNA.nunique()==len(rawcounts)
keep=set(ref.sgRNA)|set(br_ref.sgRNA)
reference_annotation=guides[['sgRNA','Gene']].drop_duplicates('sgRNA')
counts=rawcounts[rawcounts.sgRNA.isin(keep)].copy()
counts=counts.merge(reference_annotation,on='sgRNA',validate='one_to_one')
assert len(counts)==len(keep),(len(counts),len(keep))
print('Read count subset',counts.shape,'BRAF guides',sum(counts.sgRNA.isin(br)))
# One reference batch for each pDNA batch as documented in map; same for all matching screens.
# Log2FC to pDNA, center by nonessential guides within each screen: all nonessential genes up to 10 guides each selected deterministically
non_guides=guides[guides.Gene.isin(nonessential)&guides.nAlignments.eq(1)].groupby('Gene').head(4)
es_guides=guides[guides.Gene.isin(essential)&guides.nAlignments.eq(1)].groupby('Gene').head(4)
selected=set(br)|set(non_guides.sgRNA)|set(es_guides.sgRNA)
counts=rawcounts[rawcounts.sgRNA.isin(selected)].merge(guides[['sgRNA','Gene']],on='sgRNA')
assert set(br)<=set(counts.sgRNA)
print('Used control guides',len(non_guides),'nonessential genes',non_guides.Gene.nunique(),'essential',len(es_guides),'essential genes',es_guides.Gene.nunique())
cpm=np.log2(counts[ids].div(counts[ids].sum(axis=0),axis=1)*1e6+1)
lfc=pd.DataFrame(index=counts.index)
for s in terminal.SequenceID:
 b=terminal.set_index('SequenceID').loc[s,'pDNABatch']
 lfc[s]=cpm[s]-cpm['pDNA_batch_'+b]
# center median of all nonessential guides is a raw empirical null (same guide library).
nonmask=counts.Gene.isin(nonessential)
mednon=lfc[nonmask].median()
lfc=lfc.sub(mednon,axis=1)
print('Total nonessential pre-centering median distribution',mednon.describe().to_string())
lfc.insert(0,'sgRNA',counts.sgRNA);lfc.insert(1,'Gene',counts.Gene)
lfc.to_csv(A/'raw_guide_lfc.csv',index=False)
# Four-guide mean per replicate; reduces non-independent guides within each sequence.
seqmeans=lfc[lfc.Gene.eq('BRAF (673)')].set_index('sgRNA')[terminal.SequenceID].mean().rename('BRAF_raw_log2FC').rename_axis('SequenceID').reset_index().merge(terminal,on='SequenceID')
seqmeans['BRAF_guides']=4
seqmeans.to_csv(A/'raw_braf_sequence_means.csv',index=False)
print('\nBRAF per-sequence normalized raw log2 fold changes: only melanoma\n',seqmeans[seqmeans.Melanoma][['ModelID','CellLineName','PatientID','V600E','ScreenID','Days','Replicate','BRAF_raw_log2FC']].to_string(index=False))
# Between genotype comparison for only melanoma sequences; sequence and Screen collapse alternative
m=seqmeans[seqmeans.Melanoma]
for x,label in [(m,'melanoma_sequence'),(m.groupby(['ModelID','V600E'],as_index=False).BRAF_raw_log2FC.mean(),'melanoma_model'),(m.groupby(['ModelID','PatientID','V600E'],as_index=False).BRAF_raw_log2FC.mean().groupby(['PatientID','V600E'],as_index=False).BRAF_raw_log2FC.mean(),'melanoma_patient')]:
 a=x.loc[x.V600E,'BRAF_raw_log2FC'];b=x.loc[~x.V600E,'BRAF_raw_log2FC']
 t=mannwhitneyu(a,b,alternative='less')
 print(label, 'n',len(a),len(b),'median',a.median(),b.median(),'MW p',t.pvalue,'U',t.statistic)
# Gene-level mean of normalized guides across the screen; primary raw corroboration is negative relative to common-essential vs nonessential controls.
def summarize(x,label):
 a=x[x.V600E].BRAF_raw_log2FC; b=x[~x.V600E].BRAF_raw_log2FC
 return dict(label=label,n_pos=len(a),n_neg=len(b),median_pos=a.median(),median_neg=b.median(),MWp=mannwhitneyu(a,b,alternative='less').pvalue)
records=[]
for x,label in [(m,'melanoma_sequence'),(m,'melanoma_screen'),(m.groupby(['ModelID','V600E'],as_index=False).BRAF_raw_log2FC.mean(),'melanoma_model')]:
 if label=='melanoma_screen':
  x=x.groupby(['ScreenID','V600E'],as_index=False).BRAF_raw_log2FC.mean()
 records.append(summarize(x,label))
# Reference genes: per-gene/per-sequence mean guide value
for control_name,controlset in [('nonessential',nonessential),('common_essential',essential)]:
 ref_lfc=lfc[lfc.Gene.isin(controlset)].copy()
 gg=ref_lfc.groupby('Gene')[list(terminal.SequenceID)].mean()
 print('\nREFERENCE',control_name,'genes',len(gg),'median across genes for each terminal screen summary\n',gg.median(axis=0).describe().to_string())
 print('BRAF reference comparison examples\n',pd.concat([seqmeans.set_index('SequenceID').BRAF_raw_log2FC,gg.median(axis=0).rename(control_name+'_median')],axis=1).head(8).to_string())
# Also output exact BRAF guide-level values for inspection.
print('\nBRAF per-guide first 8 sequences\n',lfc[lfc.Gene.eq('BRAF (673)')].set_index('sgRNA')[list(terminal.SequenceID)[:8]].to_string())
pd.DataFrame(records).to_csv(A/'raw_braf_contrasts.csv',index=False)
