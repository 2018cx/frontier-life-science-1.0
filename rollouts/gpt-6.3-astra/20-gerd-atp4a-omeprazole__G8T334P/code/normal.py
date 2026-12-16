import gzip,tarfile,pandas as pd,numpy as np,os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
z=tarfile.open('nag.tar');frames=[]
for i in range(3):
 r=z.next();f=gzip.open(z.extractfile(r));ids=f.readline().decode().strip().split('\t');d={}
 for line in f:
  name,s=line.split(b'\t',1);name=name.decode()
  if name in 'ATP4A ATP4B HRH2 CCKBR CHRM3 KCNE2 KCNQ1 ATP1A1 PGC MUC5AC'.split():d[name]=np.fromstring(s,sep='\t',dtype=int)
 a=pd.DataFrame(d,index=ids);a['sample']=r.name[:10];frames.append(a);print(r.name,len(a), (a.iloc[:,:-1]>0).sum().to_dict())
x=pd.concat(frames);x.to_csv('tables/normal.csv');
for t in [1,2,5]:
 b=(x.ATP4A>=t)&(x.ATP4B>=t);print('threshold',t,len(x),b.sum(),'by sample',b.groupby(x['sample']).sum().to_dict(),'expected within samples',sum((a.ATP4A>=t).sum()*(a.ATP4B>=t).mean() for a in frames));print((x.drop(columns='sample')>0).groupby(b).sum().to_string());print('all receptors',((x[['HRH2','CCKBR','CHRM3']]>0).all(axis=1)&b).sum())
