import pandas as pd, re, json
f='/app/data/raw/pride/PXD027747/F021964.mztab'
lines=open(f).read().splitlines()
header=None; rows=[]
for l in lines:
 if l.startswith('PSH\t'): header=l.split('\t')[1:]
 if l.startswith('PSM\t'): rows.append(l.split('\t')[1:])
df=pd.DataFrame(rows,columns=header)
t=df[df.accession.str.contains('P02766|TTHY|TTR',case=False,na=False)].copy()
print('TTR PSMs',len(t),'unique sequences',t.sequence.nunique(),'unique flag counts',t.unique.value_counts().to_dict())
print(t[['sequence','PSM_ID','unique','search_engine_score[1]','start','end','opt_global_cv_MS:1001171_Mascot:score','reliability']].to_string(index=False))
t.to_csv('/app/analysis/tables/mouse_F021964_TTR_PSMs.tsv',sep='\t',index=False)
