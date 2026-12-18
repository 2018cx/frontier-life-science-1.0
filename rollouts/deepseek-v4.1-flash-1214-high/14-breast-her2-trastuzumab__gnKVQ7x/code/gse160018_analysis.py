import tarfile,gzip,io,pandas as pd,numpy as np
from scipy import stats
t=tarfile.open('/app/data/geo/GSE160018_RAW.tar'); dfs=[]
for m in t.getmembers():
 b=gzip.decompress(t.extractfile(m).read()); d=pd.read_csv(io.BytesIO(b),sep='\t',header=None,names=['gene','value']); d=d.set_index('gene')['value']; dfs.append(d.rename(m.name.split('_')[0]))
X=pd.concat(dfs,axis=1)
print(X.shape); print('matches ERBB2', [x for x in X.index if 'ERBB2' in str(x) or str(x).endswith('|2064')]); print([x for x in X.index if 'ERBB' in str(x)][:20])
# Compute log2 CPM normalize columns sum ~? values already normalized TPM-ish
for c in X.columns: print(c,X[c].sum(),X.loc['ERBB2|2064',c])
# log2(x+1) pair DMSO vs lapatinib for SKBR3 and BT474m1
for cell,ctrl,treat in [('SKBR3','GSM4852543','GSM4852544'),('BT474m1','GSM4852547','GSM4852548')]:
 lc=np.log2(X[ctrl]+1); lt=np.log2(X[treat]+1); fc=lt-lc
 print('\n',cell,'ERBB2 TPM',X.loc['ERBB2|2064',ctrl],X.loc['ERBB2|2064',treat],'log2FC',fc.loc['ERBB2|2064'])
 print('global fc medabs',fc.abs().median(),'nabs>1',(fc.abs()>1).sum(),'ERBB2 abs rank',int(fc.abs().rank(ascending=False).loc['ERBB2|2064']))
 print('top down',fc.sort_values().head(15).to_dict()); print('top up',fc.sort_values(ascending=False).head(15).to_dict())
