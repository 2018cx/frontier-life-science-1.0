import gzip,re
from collections import defaultdict
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import binomtest
p=Path('analysis/raw'); fields=defaultdict(dict)
with gzip.open(p/'GSE84507_family.soft.gz','rt') as fo:
 for l in fo:
  if l.startswith('^SAMPLE = '): gsm=l.strip().split(' = ')[1]; title=None
  if l.startswith('!Sample_title = '): title=l.strip().split(' = ')[1]; fields[title]['GSM']=gsm
  if l.startswith('!Sample_description = ') and re.search(r'PatNr\.\d+',l):fields[title]['donor_desc']=l.strip().split(' = ')[1]
  if l.startswith('!Sample_characteristics_ch1 = cell subtype:'):fields[title]['subtype']=l.strip().split(': ',1)[1]
  if l.startswith('!Sample_source_name_ch1 = '):fields[title]['source']=l.strip().split(' = ')[1]
meta=pd.DataFrame.from_dict(fields,orient='index'); d=pd.read_csv(p/'GSE84507_non-normalized_data.txt.gz',sep='\t',index_col=0).T.astype(float); assert d.index.is_unique and set(d.index)==set(meta.index)
x=meta.join(d[['BCR_ABL.52','BCR_ABL41','GAPDH','RPS18','mKi67']]); x['patient']=x.donor_desc.str.extract(r'PatNr\.(\d+)').astype(int); x['phase']=np.select([x.donor_desc.str.startswith('nBM'),x.donor_desc.str.contains('_Dx'),x.donor_desc.str.contains('_TKI')],['nBM','Dx','TKI'],default='unknown'); x['pb']=x.donor_desc.str.endswith('_PB'); print('sources',x.groupby(['phase','pb','source']).size().to_string()); print('assays',list(x.columns)); print('Ct distribution',x[['BCR_ABL.52','BCR_ABL41','GAPDH','RPS18']].describe().to_string());
for ct in [40,30,25]:
 for require_hk in [False,True]:
  xx=x[(x.GAPDH<40)&(x.RPS18<40)].copy() if require_hk else x.copy(); k=['BCR_ABL.52','BCR_ABL41']; xx['detected']=(xx[k]<ct).any(axis=1); res=xx.groupby(['patient','phase','pb']).detected.agg(['sum','size','mean']); print('\nCt <',ct,'both HK detected filter',require_hk); print(xx.groupby('phase').detected.agg(['sum','size','mean']).to_string()); print('by assay',xx.groupby('phase')[k].agg(lambda a:sum(a<ct)).to_dict()); tab=xx[~xx.pb].groupby(['patient','phase']).detected.mean().unstack(); paired=tab.dropna(subset=['Dx','TKI']); diff=paired.TKI-paired.Dx; print('BM-only pair deltas',diff.round(4).to_dict(),'median',diff.median(),'sign p',binomtest(sum(diff<0),sum(diff!=0)).pvalue,'TKI donors with detections',sum(tab.TKI>0),'of',tab.TKI.notna().sum());
  if ct==40 and require_hk:
   print(res.to_string());res.to_csv('analysis/tables/GSE84507_donor_phase.csv'); xx.to_csv('analysis/tables/GSE84507_cells.csv',index_label='well');
for name in ('GSE130404.soft.gz.www','GSE44589.soft.gz.www'):
 z=p/name
 if not z.exists(): continue
 ls=[l.strip() for l in z.open() if l.startswith(('!Sample_characteristics_ch1 = disease stage:','!Sample_characteristics_ch1 = bcr-abl1 at 3 month:'))]; from collections import Counter
 print(name,Counter(ls))
