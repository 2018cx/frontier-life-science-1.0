from pathlib import Path
import pandas as pd,numpy as np,re
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests
OUT=Path('/app/analysis/tables')
raw=pd.read_csv('/app/data/raw/geo/GSE216458_IL23R_rawcount_matrix.csv.gz',index_col=0)
normalized=pd.read_csv('/app/data/raw/geo/GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0)
meta=pd.DataFrame(index=raw.columns)
meta['subject']=[re.match(r'^(.+?)_(?:IL12|IL1b|IL23|Unstimulated)',x).group(1) for x in meta.index]
meta['genotype']='WT'
meta.loc[meta.subject.str.startswith('TYK2_P1104A'),'genotype']='P1104A'
meta.loc[meta.subject.eq('TYK2'),'genotype']='KO'
meta.loc[meta.subject.eq('IL12RB1'),'genotype']='IL12RB1'
meta.loc[meta.subject.str.startswith('IL23R_R381Q'),'genotype']='R381Q'
conditions=['unstim','IL1b','IL12','IL23','IL1b_IL23']
meta['condition']=['unstim' if 'Unstimulated' in x else 'IL1b_IL23' if 'IL1b_2_5ng_ml_IL23' in x else 'IL12' if 'IL12_50ng' in x else 'IL1b' if 'IL1b' in x else 'IL23' for x in meta.index]
assert len(meta)==75 and set(meta.condition)==set(conditions)
for sub in meta.subject.unique(): assert sum(meta.subject==sub)==5
print('Donor groups',meta.groupby('genotype').subject.nunique().to_dict())
print(meta.groupby(['genotype','condition']).size())
meta.to_csv(OUT/'GSE216458_verified_design.csv')
# Within-subject log2 normalized expression differences
responses=pd.DataFrame(index=raw.index)
for sub in meta.subject.unique():
 base=meta.index[(meta.subject==sub)&(meta.condition=='unstim')].item()
 for col in meta.index[meta.subject==sub]:
  label=sub+'_'+meta.at[col,'condition']
  responses[label]=(normalized[col]-normalized[base]).to_numpy()
responses.to_csv(OUT/'GSE216458_within_donor_log2_responses.csv')
# Healthy controls have n=9 per stimulation and carrier donors n=2. No cell counts treated as donor replication.
summary=[]
for condition in ['IL23','IL1b_IL23','IL12','IL1b']:
 wt=[sub for sub in meta.subject.unique() if meta.at[meta.index[meta.subject==sub][0],'genotype']=='WT']
 carriers=[sub+'_'+ '1' if False else sub for sub in meta.subject.unique() if meta.at[meta.index[meta.subject==sub][0],'genotype']=='P1104A']
 wt_delta=responses[[sub+'_'+condition for sub in wt]]
 ca_delta=responses[[sub+'_'+condition for sub in carriers]]
 tab=pd.DataFrame({'carrier1_log2response':ca_delta.iloc[:,0], 'carrier2_log2response':ca_delta.iloc[:,1], 'wt_n':len(wt),'wt_response_mean':wt_delta.mean(axis=1),'wt_response_sd':wt_delta.std(axis=1),'carrier_response_mean':ca_delta.mean(axis=1)})
 tab['delta_carrier_vs_wt']=tab.carrier_response_mean-tab.wt_response_mean
 tab['carrier_abs_z_vs_healthy_distribution']=(tab.delta_carrier_vs_wt.abs()*np.sqrt(len(wt)/(len(wt)-1))/tab.wt_response_sd)
 tab.sort_values('delta_carrier_vs_wt').to_csv(OUT/f'GSE216458_{condition}_response_summary.csv')
 print('\nRESPONSE',condition);print(tab.loc[[g for g in ['IL17A','IL17F','IL22','CCL20','IFNG','STAT3','STAT4','TYK2','MX1','OAS1','LY6E','SOCS3','RORC','TBX21'] if g in tab.index]].round(3).to_string())
# Stimulated expression model includes each subject's logged paired baseline as continuous precision offset.
# One observation per donor per condition, not pseudoreplication of baseline over different contrasts.
for condition in ['IL23','IL1b_IL23','IL12','IL1b']:
 subjects=[sub for sub in meta.subject.unique() if meta.at[meta.index[meta.subject==sub][0],'genotype'] in ['WT','P1104A']]
 samples=[meta.index[(meta.subject==sub)&(meta.condition==condition)].item() for sub in subjects]
 counts=raw[samples].T
 keep=(counts.sum(axis=0)>10)&((counts>0).sum(axis=0)>=3)
 counts=counts.loc[:,keep]
 m=pd.DataFrame(index=samples)
 m['genotype']=['P1104A' if sub.startswith('TYK2_P1104A') else 'WT' for sub in subjects]
 m['baseline_size']=[normalized[meta.index[(meta.subject==sub)&(meta.condition=='unstim')].item()].sum() for sub in subjects]
 m['baseline_size']=np.log(m.baseline_size)
 dds=DeseqDataSet(counts=counts,metadata=m,design='~baseline_size+genotype',ref_level=['genotype','WT'],quiet=True)
 dds.deseq2();stat=DeseqStats(dds,contrast=['genotype','P1104A','WT'],quiet=True);stat.summary()
 res=stat.results_df.copy();res.to_csv(OUT/f'GSE216458_{condition}_stim_genotype_deseq.csv',index_label='Symbol')
 print('\nMODEL',condition,ddf) if False else None
 print('design',dds.obsm['design_matrix'].columns.to_list(),'n_donors',len(samples),'n_counts',counts.shape)
 print(res.sort_values('padj').head(5).round(4).to_string())
 for g in [x for x in ['IL17A','IL17F','IL22','CCL20','IFNG','STAT3','SOCS3','TYK2'] if x in res.index]:
  print('MODELGENE',g,res.loc[g].round(4).to_dict())
