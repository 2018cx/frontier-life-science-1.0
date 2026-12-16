from phenotypes import matrix,platform,T
import numpy as np,pandas as pd
from scipy.stats import t
x,m=matrix('GSE18010.matrix.gz'); an=platform('GPL1261',['Ccl11','Ccl24','Postn','Muc5ac','Serpinb2','Il4ra','Actb','Gapdh','Il13','Il4','Il17a','Il17f','Ccl2','Ccl17','Retnla','Arg1','Chil3','Stat6','Mx1','Ifit1']);print('selected probes',an)
x=x.loc[x.index.intersection(an)];print('selected raw range',x.min().min(),x.max().max());assert x.min().min()>0;x=np.log2(x)
s=np.array(m['source_name_ch1'][0]); print(pd.Series(s).value_counts().to_dict());r=np.char.find(s,'R576')>=0; stim=np.char.find(s,'IL-13tg')>=0;groups=[~r&~stim,~r&stim,r&~stim,r&stim];x=x.sub(x.loc[:,groups[0]].median(axis=1),axis=0); x=x.groupby(x.index.map(an)).median(); x.loc['Type2 score']=x.loc[['Ccl11','Ccl24','Muc5ac','Postn','Arg1','Retnla','Chil3']].mean()
ans=[]
for g,y in x.iterrows():
 n=np.array([mask.sum() for mask in groups]); d=np.array([y[mask].mean() for mask in groups]); v=np.array([y[mask].var(ddof=1) for mask in groups])/n; h=np.diff(d[2:])[0]-np.diff(d[:2])[0]; df=v.sum()**2/np.sum(v**2/(n-1)); a=t.ppf(.975,df)*np.sqrt(v.sum()); p=2*t.sf(abs(h/np.sqrt(v.sum())),df);ans.append([g,d[1]-d[0],d[3]-d[2],h,h-a,h+a,p]);
res=pd.DataFrame(ans,columns=['gene','IL13_effect_Q_log2','IL13_effect_R_log2','interaction_log2','L95','U95','nominal_p']); print(res.round(4).to_string(index=False));res.to_csv(T/'allele_perturbation.tsv',sep='\t',index=False)
