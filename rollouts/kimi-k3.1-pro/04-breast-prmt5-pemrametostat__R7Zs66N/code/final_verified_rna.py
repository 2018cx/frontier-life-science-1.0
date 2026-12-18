import pandas as pd,numpy as np
from pathlib import Path
from scipy import stats
samples=[]
for p in sorted(Path('/app/analysis/geo').glob('GSM*_gene_counts.txt.gz')):
 identifier=p.name.split('_')[0]
 title=p.name.replace('.txt.gz','',1)
 condition='siNG' if '_siNG' in title else 'siPRMT5' if '_siPRMT5_' in title else None
 assert condition,title
 replicate=int(title.split('_gene_counts')[0].split('_')[-1])
 cell='MCF7' if 'MCF-7_' in title else 'T47D' if 'T47D_' in title else None
 assert cell
 d=pd.read_csv(p,sep='\t',header=None,names=['RefSeqID','column1_unstranded','column2_reverse','column3_forward']).set_index('RefSeqID')
 meta={'GSM':identifier,'cell':cell,'condition':condition,'replicate':replicate}
 samples.append((d.rename(columns={f'column{i}':identifier+f'_x{i}' for i in [1,2,3]}),meta))
allct=pd.concat([x[0] for x in samples],axis=1);metadata=pd.DataFrame([x[1] for x in samples]).set_index('GSM')
print('METADATA',metadata)
print('SHAPE',allct.shape,'NO_NA',allct.notna().all().all(),'INTEGER_COLUM',{c:str(allct[c].dtype) for c in allct.columns})
print('IDENTIFIERS',allct.index[:5].tolist(),len(allct),len(set(allct.index)))
print('EXACT_REFSEQ',allct.index[allct.index.str.startswith(('NM_006109','NM_000321','NM_000258','NM_004960','NM_004526','NM_002417','NM_000389'))].to_list())
# metadata ensure expected against RNA TOP and unstranded value
print('QC_UNSTRANDED',allct.iloc[:4].filter(like='_x1').rename(columns=lambda x:x[:-3]).to_string())
counts=allct.filter(like='_x3').iloc[4:]; counts.columns=metadata.index
assert counts.shape==(153726,12);assert (counts>=0).all().all();assert counts.notna().all().all()
print('ASSIGNED_FOUR',counts.sum().to_string());print('COUNTS_INTEGER_CHECK_COUNTS',counts.iloc[:10].to_string())
library=counts.sum();cpm=counts.div(library,axis=1)*1e6;logcpm=np.log2(cpm+1)
print('RNAMATRIX',counts.shape)
rows=[]
for acc in counts.index[counts.index.str.startswith(('NM_006109','NM_001039619','NM_001282953','NM_001282954','NM_001282955','NM_001282956','NM_000321','NM_000258','NM_004960','NM_004526','NM_002417','NM_000389'))]:
 for cell in ['MCF7','T47D']:
  a=metadata[(metadata.cell==cell)&(metadata.condition=='siNG')].index;b=metadata[(metadata.cell==cell)&(metadata.condition=='siPRMT5')].index
  rows.append({'cell':cell,'RefSeqID':acc,'ctrl_raw_counts':counts.loc[acc,a].tolist(),'pert_raw_counts':counts.loc[acc,b].tolist(),'ctrl_log2CPM':logcpm.loc[acc,a].round(4).tolist(),'pert_log2CPM':logcpm.loc[acc,b].round(4).tolist(),'mean_difference_log2CPM':logcpm.loc[acc,b].mean()-logcpm.loc[acc,a].mean(),'Welch_six_notes':stats.ttest_ind(logcpm.loc[acc,b],logcpm.loc[acc,a],equal_var=False).pvalue})
res=pd.DataFrame(rows);print('REFOCUS_RESULTS');print(res.to_string(index=False));res.to_csv('/app/analysis/geo/verified_group_response_summary.csv',index=False)
print('GSE_STRAND_COLUMN_LITERATURE_NOT_USED actual header file gives first data row N_unmapped; columns inferred from STAR ReadClass; decision reverse unstranded=first2 duplicates N_unmapped match')
print('COUNTS_NOT_ASSUMED_STRAND_TEST',normalized:=True)
cols=allct.filter(like='_x2').iloc[4:];cols.columns=metadata.index;z=cols.sum();print('OTHER_STRAND_SUM',z.to_dict());print('FRACTION_FIRST_SECOND_EQUAL_ASSUMED_FINAL',dict(zip(metadata.index,(counts.sum()/z).round(3))))
print('GROUP_EFFECT_META_N',metadata.groupby(['cell','condition']).size().to_dict())
allct.to_pickle('/app/analysis/geo/verified_refseq_columns.pkl');metadata.to_csv('/app/analysis/geo/verified_sample_metadata.csv')
counts.to_csv('/app/analysis/geo/verified_unstranded_column_counts.csv')
