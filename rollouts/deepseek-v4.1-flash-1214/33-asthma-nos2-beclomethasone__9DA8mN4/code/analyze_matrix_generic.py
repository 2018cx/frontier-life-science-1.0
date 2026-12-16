import gzip,sys,re,json
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
path=sys.argv[1]; probe=sys.argv[2] if len(sys.argv)>2 else None
with gzip.open(path,'rt',errors='replace') as f: lines=f.readlines()
# parse sample labels: collect all characteristics lines and titles
ch=[ [x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('!Sample_characteristics_ch1')]
titles=next(([x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('!Sample_title')),None)
accs=next(([x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('!Sample_geo_accession')),None)
header=next(([x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('"ID_REF"')),None)
print('n samples',len(header), 'n char lines',len(ch))
for k,c in enumerate(ch):print('CHAR',k, pd.Series(c).value_counts().head(10).to_dict())
print('title examples',titles[:3] if titles else None)
# parse data
inside=False;arr=[];pids=[]
for l in lines:
 if l.startswith('"ID_REF"'):inside=True;continue
 if l.startswith('!series_matrix_table_end'):break
 if inside:
  v=l.rstrip('\n').split('\t'); pids.append(v[0].strip('"')); arr.append([float(x) if x else np.nan for x in v[1:]])
a=np.array(arr);print('data shape',a.shape,'missing',np.isnan(a).sum())
