import pandas as pd,numpy as np,re
from pathlib import Path
p=Path('data/raw'); out=Path('analysis/tables')
m=pd.read_csv(p/'Model.csv').query('DepmapModelType=="LUAD" and ModelType=="Cell Line"');print('engineered or selected derivatives',m.loc[m.EngineeredModel.notna()|m.CulturedResistanceDrug.notna(),['CellLineName','EngineeredModel','CulturedResistanceDrug']].to_dict('records'));m=m[m.EngineeredModel.isna()&m.CulturedResistanceDrug.isna()].copy()
c=pd.read_csv(p/'ccle_cbio_clin',sep='\t',skiprows=4).rename(columns={'DEPMAPID':'ModelID'});c=c[c.MUTATION_RATE.notna()|c.SAMPLE_ID.isin(pd.read_json(p/'cbioEGFR').sampleId)][['ModelID','SAMPLE_ID']];print('legacy CCLE unique sample mapping',not c.ModelID.duplicated().any()); m=m.merge(c,on='ModelID')
v=pd.read_json(p/'cbioEGFR'); v=v[v.mutationType.ne('Silent')]
def classify(v):
 calls=';'.join(sorted(set(v))); ds=any(re.fullmatch(r'L858R',k) for k in v); de=any(re.match(r'^(?:[A-Z](?:74[5-9]|75[0-4])_)?[A-Z](?:74[5-9]|75[0-4])del',k) for k in v)
 return pd.Series({'group':'both' if ds and de else ('L858R' if ds else ('ex19del' if de else ('other' if calls else 'WT'))),'calls':calls,'T790M':'T790M' in v})
m=m.join(m.SAMPLE_ID.map(lambda s:sorted(v.loc[v.sampleId.eq(s),'proteinChange'].dropna())).apply(classify));print('LUAD cohort with mutation profile:',m.groupby('group').size().to_dict());print(m.loc[m.group.ne('WT'),['ModelID','CellLineName','group','calls']].to_string(index=False));m[['ModelID','CellLineName','PatientID','CCLEName','SAMPLE_ID','group','calls','T790M','SangerModelID']].to_csv(out/'cohort_legacy.tsv',sep='\t',index=False)
