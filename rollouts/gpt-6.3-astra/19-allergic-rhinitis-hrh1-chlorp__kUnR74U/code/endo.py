import pandas as pd,numpy as np,glob
from scipy.stats import spearmanr
x=pd.read_csv(glob.glob('58663*RPKM*')[0],sep='\t',low_memory=False);x.GeneID=pd.to_numeric(x.GeneID,errors='coerce');sym=x.dropna(subset=['GeneID']).groupby('GeneID').Symbol.first();x=x.groupby('GeneID').mean(numeric_only=True).iloc[:,-6:];print(x.columns);x.columns=['U1','U2','V1','V2','H1','H2'];z=np.log2(x+.25);df=pd.DataFrame({'gene':sym,'hist':(z.H1+z.H2-z.U1-z.U2)/2,'vegf':(z.V1+z.V2-z.U1-z.U2)/2,'rpkm':x.mean(axis=1)})
for name,n in [('211726',3),('147333',2)]:
 a=pd.read_csv(name+'counts.gz',sep='\t',index_col=0);a=a if n==3 else a.iloc[:,[2,3,0,1]];b=a.loc[a.min(axis=1)>0];sf=b.div(np.exp(np.log(b).mean(axis=1)),axis=0).median();norm=a/sf;print(name,a.columns.tolist(),sf.round(3).tolist());df['mean'+str(n)]=norm.mean(axis=1);df['KD'+str(n)]=np.log2((norm.iloc[:,n:].mean(axis=1)+1)/(norm.iloc[:,:n].mean(axis=1)+1));
 for g in ['HRH1','HRH2','HRH3','HRH4','PECAM1','VWF','GAPDH','ICAM1','SELE','VCAM1','EGR1','FOS','IL6']:
  for i in sym[sym==g].index.intersection(a.index):print(g,int(i),a.loc[i].tolist(),round(df.loc[i,'KD'+str(n)],3))
print(x.loc[sym.isin(['HRH1','HRH2','HRH3','HRH4','SELE','ICAM1','VCAM1'])]);df.to_csv('effects.tsv',sep='\t');m=df.query('mean2>=20 and mean3>=20 and rpkm>=1');print(len(m),m[['hist','vegf','KD2','KD3']].corr('spearman')); 
for stim in ['hist','vegf']:
 top=m.nlargest(100,stim);print(stim,top.gene.head(12).tolist());print(top[['KD2','KD3']].median(),(top[['KD2','KD3']]<0).sum());print('both down',((top.KD2<0)&(top.KD3<0)).sum());print(top[['gene','hist','vegf','KD2','KD3']].head(8).round(2))
