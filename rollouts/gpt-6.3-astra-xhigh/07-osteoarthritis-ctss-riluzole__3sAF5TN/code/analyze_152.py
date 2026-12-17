from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import wilcoxon
R=Path(__file__).resolve().parent;O=R/'results';fs=list(O.glob('*_152.csv.gz'));z=[]
for f in fs:
 x=pd.read_csv(f);kind=f.name.split('_')[0];donor=f.name.split('_')[1];x['kind']=kind;x['donor']=donor;z.append(x)
z=pd.concat(z);z['cart_score']=np.log1p(z[['ACAN','COL2A1','SOX9','COMP','COL9A1','COL11A1']].div(z.umi,axis=0)*1e4).mean(1);z['cat_score']=np.log1p(z[['MMP1','MMP3','MMP13','ADAMTS4','ADAMTS5']].div(z.umi,axis=0)*1e4).mean(1);z['immune_score']=np.log1p(z[['PTPRC','TYROBP','LST1','FCER1G','CD68','AIF1','CSF1R','CD14']].div(z.umi,axis=0)*1e4).mean(1);z['det']=(z.CTSS>0)
# Paired oLT (minimally damaged) vs MT (damaged), per donor; use chondrocyte score and exclude cells with >=2 immune markers.
rows=[]
for d in ['113','116','118']:
 for k in ['oLT','MT']:
  a=z[(z.donor==d)&(z.kind==k)];immune=(a[['PTPRC','TYROBP','LST1','FCER1G','AIF1','CSF1R']]>0).sum(1)>=2;a=a[~immune];rows.append(dict(donor=d,kind=k,n=len(a),CTSS=a.CTSS.sum(),detect=100*a.det.mean(),CPM=1e6*a.CTSS.sum()/a.umi.sum(),cat=a.cat_score.mean(),cart=a.cart_score.mean()))
df=pd.DataFrame(rows);print(df.round(4).to_string(index=False));
for metric in ['detect','CPM','cat','cart']:
 a=df[df.kind=='MT'].set_index('donor')[metric];b=df[df.kind=='oLT'].set_index('donor')[metric];print(metric,'MT-oLT',np.round((a-b).values,4),'median',np.median(a-b),'p',wilcoxon(a,b).pvalue)
# Within cartilage cells, CTSS vs marker programs after immune filter.
a=z[z.kind.isin(['MT','oLT'])];immune=(a[['PTPRC','TYROBP','LST1','FCER1G','AIF1','CSF1R']]>0).sum(1)>=2;a=a[~immune];print('cells',len(a),'CTSS detected',a.det.mean(),'Spearman',a.CTSS.corr(a.cat_score,method='spearman'),'CTSS/cart',a.CTSS.corr(a.cart_score,method='spearman'));z.to_csv(O/'gse152805_cells.csv.gz',index=False)
