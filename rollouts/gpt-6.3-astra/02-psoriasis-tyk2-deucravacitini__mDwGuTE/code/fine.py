import pandas as pd,numpy as np
from scipy.special import softmax
g=pd.read_pickle('geno.pkl');d=pd.read_csv('merged.tsv',sep='\t',index_col=0);ids=['rs34536443','rs12720356','rs35018800','rs2304256'];g=g.loc[:,g.std()>0];d=d.loc[g.columns];print(len(d),d.index.is_unique);X=((g-g.mean())/g.std()).values;R=X.T@X/(len(g)-1);I=d.index.get_indexer(ids)
for i in I:
 print('testing',d.index[i]);J=I[I!=i];r=R[:,J]@np.linalg.inv(R[J,:][:,J]);v=1-(r*R[:,J]).sum(1);keep=(v>.05)&(abs(R[:,i])>.45);print('candidates',sum(keep));
 for W in [.1,.3]:
  logbf=0
  for b,s in [('beta','sebeta'),('beta_EUR','se_EUR')]:
   z=(d[b]/d[s]).values;z=(z-r@z[J])/np.sqrt(np.maximum(v,.05));shrink=W**2/(W**2+d[s].values**2/np.maximum(v,.05));logbf+=.5*(np.log1p(-shrink)+shrink*z*z)
  w=pd.Series(softmax(logbf[keep]),index=d.index[keep]);print(W,w.nlargest(5).round(5).to_dict(),'index weight',w.iloc[w.index.get_loc(d.index[i])])
