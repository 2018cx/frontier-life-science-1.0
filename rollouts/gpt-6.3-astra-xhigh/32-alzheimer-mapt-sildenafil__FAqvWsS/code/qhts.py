from pathlib import Path
import os, numpy as np, pandas as pd,scipy.stats as st
from rdkit import Chem
os.chdir(Path(__file__).resolve().parent)
key=Chem.MolToInchiKey(Chem.MolFromMolFile('sildenafil.sdf'));out=[];grids=[];summ=[]
for i in [1460,1468,1463]:
 d=pd.read_csv(f'tables/aid{i}.tsv.gz',sep='\t');v=d.filter(regex='^Activity at ');sid=d.PUBCHEM_SID;drug=d.PUBCHEM_CID==135398744;smiles=d.loc[drug,'PUBCHEM_EXT_DATASOURCE_SMILES'];assert all(Chem.MolToInchiKey(Chem.MolFromSmiles(s))==key for s in smiles);assert drug.sum()==2;print('AID',i,len(d),key)
 sel=v[drug].notna().iloc[0];f=v.loc[:,sel];g=f[~v.isna().eq(sel,axis='columns').any(axis=1)].copy();g.index=sid.loc[g.index].astype(int);print('exact grid',g.shape,'distinct SID',g.index.nunique(),'max duplicated SID',g.index.value_counts().max());print('grid',list(g.columns));idx=sid[drug].astype(int);assert g.index.is_unique
 grid=np.array([float(c.split()[2]) for c in g]);grids.append(grid);u=g.to_numpy();trend=u@((np.log10(grid)-np.log10(grid).mean())/np.sum((np.log10(grid)-np.log10(grid).mean())**2));delta=u[:,-2:].mean(axis=1)-u[:,:2].mean(axis=1);raw=g.copy();raw.columns=range(6);raw.to_csv('tables/grid'+str(i)+'.csv.gz');q=np.percentile(u,[5,50,95],axis=0);print('library percentiles 5/50/95',q.round(2));print('library delta p5/50/95',np.percentile(delta,[5,50,95]));summ.append(pd.Series(delta,index=g.index,name=str(i)))
 for j in idx:
  k=g.index.get_loc(j);a=u[k];print('SID',j,'values',a,'delta high two-low two',delta[k],'pct',st.percentileofscore(delta,delta[k]),'slope per log10',trend[k],'pct',st.percentileofscore(trend,trend[k]),'max abs',np.abs(a).max());out.extend([[i,j,*t] for t in zip(grid,a,*q)])
res=pd.DataFrame(out,columns='AID SID uM value p05 median p95'.split());res.to_csv('tables/qhts.csv',index=False)
z=pd.concat(summ,axis=1).dropna();print('All three, matched SID',len(z));print(z.loc[idx]);print('q.01 .05 .5 .95 .99',z.quantile([.01,.05,.5,.95,.99]));
for threshold in [30,40,50]:
 y=z.loc[(z['1460']<-threshold)&(z['1468']<-threshold)&(z['1463'].abs()<20)];print('joint decreases greater than',threshold,'points; abs counter delta<20',len(y));
 if threshold==40:
  print('first by SID as empirical response example',y.sort_index().head(1));
  for k in [1460,1468,1463]:print(k,pd.read_csv('tables/grid'+str(k)+'.csv.gz',index_col=0).loc[y.index.min()].to_numpy())
