from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
r=Path('/app/analysis')
# explicit numerical QT from compact tables, no other lookups
f=pd.read_pickle(r/'breast_gene_effects.pkl');p=f['PRMT5 (10419)'];assert len(f)==51 and len(f.columns)==18443
print('PRMT5_MEAN',p.mean(),'MEDIAN',p.median(),'RANK',f.median().rank()['PRMT5 (10419)'],'BELOW_MINUS1',(p<-1).mean())
qc=pd.read_csv(r/'depmap24q2/AchillesScreenQCReport.csv');x=qc[(qc.ModelID=='ACH-000019')&(qc.Library=='Avana')];print('MCF7QC',x[['ScreenNNMD','ScreenROCAUC','PassesQC']].to_dict('records'))
raw=pd.read_csv(r/'prmt5_raw_guide_counts.csv',index_col=0);raw=raw.loc[:,~raw.columns.duplicated()];print('RAW shape',raw.shape);print(raw.loc[['MCF7-311cas9-RepA_p4_Avana-3','MCF7-311cas9-RepB_p4_Avana-3','pDNA_batch_Avana-3']].to_string())
confirmed=(r/'geo/confirmed_transcript_group_tests.json').exists();print('RNA final grouping process included but not sourced as positives',confirmed)
report=Path('/app/proof/report.md');txt=report.read_text()
for k in ['first two controlled screening cuts','experiment intry-reflection',' biased','intry','occupied inhibitor','a occupied','No activity concentration','physiological/blocking','equiv','biotypes','press']:
 if k in txt:print('PHRASE',k)
print('WORDS',len(txt.split()),'CHAR',len(txt),'BYTES',report.stat().st_size)
print('FILES FINAL', list(str(x) for x in [report,r/'depmap_essential.log',r/'structure_9mgl/struct_validation_final.log']))
