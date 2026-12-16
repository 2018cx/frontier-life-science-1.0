from pathlib import Path
import pandas as pd,numpy as np
from itertools import combinations
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
D=Path(__file__).parent
fs=sorted(D.glob('GSM772*.gz')); assert len(fs)==9
X=pd.concat([pd.read_csv(p,sep='\t').groupby('Gene symbol').sum().iloc[:,0].rename(p.name.split('_',1)[1][:-7]) for p in fs],axis=1); X.columns=[p.name[:-7] for p in fs]
print('groups',list(X.columns),'symbols',len(X),'library totals',list(X.sum()))
pos=X.loc[(X>0).all(axis=1)]; sf=(pos.div(np.exp(np.log(pos).mean(axis=1)),axis=0)).median(axis=0); sf=sf/np.exp(np.log(sf).mean()); print('size factors',sf.round(3).tolist()); N=X.div(sf,axis=1)
for g in ['GLA','A4GALT','NAGA','GAA','GLB1','GBA','GBA1','CTSB','CTSD','LAMP1','LAMP2','NPC1','SQSTM1','UGCG','B4GALT5']:
 if g not in X.index: continue
 a=N.loc[g].to_numpy(); m=a.reshape(3,3).mean(axis=1); print(g,'raw',X.loc[g].to_list(),'norm means',m.round(1).tolist(),'log2 changes',np.log2((m[[1,2]]+1)/(m[0]+1)).round(3).tolist())
Y=np.log2(N.loc[(X>=10).sum(axis=1)>=3]+1).to_numpy().T
center=Y.mean(0); pca=PCA(n_components=3); pc=pca.fit_transform(Y);print('filtered',Y.shape[1],'PCA variance',pca.explained_variance_ratio_.round(3).tolist(),'PCs',pc.round(3).tolist()); assert not np.isnan(Y).any()
def stat(a,b,c):
 mm=np.array([Y[list(u)].mean(0) for u in [a,b,c]]); d=cdist(mm,mm)/Y.shape[1]**0.5
 return d[0,1]-d[0,2],d[0,1],d[0,2],d[1,2]
a,b,c=range(3), range(3,6), range(6,9); out=stat(a,b,c); vals=[]
for p in combinations(range(9),3):
 rest=sorted(set(range(9))-set(p))
 for q in combinations(rest,3): vals.append(stat(p,q,sorted(set(rest)-set(q)))[0]);
print('centroid distances gap WT-KO WT-dual KO-dual',out,'permutation one-sided exploratory',np.mean(np.asarray(vals)>=out[0]-1e-12),len(vals))
N.to_csv(D/'geo_normalized.tsv.gz',sep='\t');
