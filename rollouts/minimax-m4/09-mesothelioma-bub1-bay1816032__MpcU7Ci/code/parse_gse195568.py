import pandas as pd, numpy as np
from scipy import stats
f='/app/analysis/GSE195568_matrix.txt.gz'
df=pd.read_csv(f,sep='\t')
print(df.shape,df.columns.tolist())
print(df[df['Gene-Name'].isin(['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','CDC20','CCNB1','CCNA2','CDKN1A'])].to_string(index=False))
# controls only: Met5A, *_ctrl_*; exclude drug/washout
ctrl=[c for c in df.columns if c=='Met5A' or '_ctrl_' in c]
print('controls',ctrl)
for gene in ['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','CDC20','CCNB1','CCNA2','CDKN1A']:
 r=df[df['Gene-Name']==gene]
 if len(r)==0: continue
 vals=r.iloc[0][ctrl].astype(float)
 groups=['normal' if c=='Met5A' else c.split('_')[0] for c in ctrl]
 print('\n',gene)
 for g in sorted(set(groups)):
  x=vals[[i for i,gg in enumerate(groups) if gg==g]]
  print(g,len(x),x.tolist(),'mean',x.mean())
 # normal vs all MPM controls
 x=vals.values; norm=vals[[c=='Met5A' for c in ctrl]].values; mpm=vals[[c!='Met5A' for c in ctrl]].values
 print('normal',norm,'MPM n',len(mpm),'mean',mpm.mean(),'median',np.median(mpm),'log2 ratio mean',np.log2((mpm.mean()+0.5)/(norm.mean()+0.5)))
