from pathlib import Path
import io,sys,hashlib
from scipy.stats import mannwhitneyu
import pandas as pd,numpy as np
p=Path('analysis/raw'); f=pd.read_csv(p/'OmicsFusionFiltered.csv'); m=pd.read_csv(p/'Model.csv'); g=f.loc[f.FusionName.eq('BCR--ABL1')].copy(); print('fusion detected',g.ModelID.nunique(),'available annotated models',f.ModelID.nunique(),'junction count min/max',g.JunctionReadCount.min(),g.JunctionReadCount.max()); print(g[['LeftBreakpoint','RightBreakpoint']].value_counts().to_string());
source=p/'CRISPRGeneEffect.csv'; cols=['ABL1 (25)','ABL2 (27)','BCR (613)','RPA3 (6119)','KIT (3815)','PDGFRB (5159)','DDR1 (780)'];
if not source.exists():
 # Reproducible contiguous prefix of the original row-ordered public file; no partly read sample.
 raw=(p/'CRISPRGeneEffect_prefix_115000000.csv').read_bytes()
 assert len(raw)>114_000_000
 print('prefix nbytes and sha256',len(raw),hashlib.sha256(raw).hexdigest()); source=io.BytesIO(raw)
x=pd.read_csv(source,usecols=['Unnamed: 0']+cols).rename(columns={'Unnamed: 0':'ModelID'}); assert x.ModelID.is_monotonic_increasing and x.ModelID.is_unique; print('screen matrix scope',len(x),x.ModelID.iloc[[0,-1]].tolist()); d=x.merge(m[['ModelID','PatientID','CellLineName','Stage','OncotreeCode','OncotreeLineage']],on='ModelID',validate='one_to_one'); d['fusion']=d.ModelID.isin(g.ModelID);d=d[d.fusion|d.OncotreeCode.ne('CMLBCRABL1')]; d=d[d.ModelID.isin(f.ModelID)]; d=d.sort_values('ModelID').drop_duplicates('PatientID'); d['group']=np.select([d.fusion&d.OncotreeCode.eq('CMLBCRABL1'),d.fusion,d.OncotreeLineage.eq('Myeloid'),d.OncotreeLineage.eq('Lymphoid')],['CML+','other fusion+','myeloid no call','lymphoid no call'],default='other no call'); print('selected groups',d.group.value_counts().to_dict()); print(d[d.fusion][['ModelID','CellLineName','Stage','group']+cols].to_string(index=False));print('median\n',d.groupby('group')[cols].median().to_string()); print('N\n',d.groupby('group')[cols].count().to_string());
for gene in cols:
 a=d.loc[d.group.eq('CML+'),gene].dropna();b=d.loc[d.group.eq('myeloid no call'),gene].dropna();r=mannwhitneyu(a,b,alternative='less',method='exact');print('CML+ vs myeloid no call',gene,'P(case less than control)',1-r.statistic/(len(a)*len(b)),'nominal rank p',r.pvalue)
d.to_csv('analysis/tables/depmap_selected.csv',index=False)
