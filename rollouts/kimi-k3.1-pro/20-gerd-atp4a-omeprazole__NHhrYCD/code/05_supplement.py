from pathlib import Path
from scipy.io import mmread
from scipy import stats
import pandas as pd
import numpy as np
import gzip
root=Path(__file__).resolve().parent.parent
f=pd.read_csv(root/'data/geo/GSE302888/features.tsv.gz',sep='\t',header=None)
m=mmread(gzip.open(root/'data/geo/GSE302888/matrix.mtx.gz')).tocsr()
ix={g:i for i,g in enumerate(f[1])}
genes=['ATP4A','ATP4B','HRH2','CCKBR','CHRM3','KCNE2','EPCAM','CHGA','PTPRC','LUM','COL1A1','ATP12A']
d=pd.DataFrame(m[[ix[g] for g in genes]].T.todense(),columns=genes)
depth=np.asarray(m.sum(axis=0)).ravel();n_features=np.asarray((m>0).sum(axis=0)).ravel()
anch=d.ATP4A+d.ATP4B
rows=[]
for threshold,anchor in [('count>0',anch>0),('sum>=5',anch>=5),('sum>=20',anch>=20),('both_detected',((d.ATP4A>0)&(d.ATP4B>0)))]:
 outputs={}
 for marker in ['ATP4A','ATP4B','HRH2','CCKBR','CHRM3','KCNE2','CHGA']:
  outputs[marker]=[int((d.loc[anchor,marker]>0).sum()),int((d.loc[anchor,marker]>0).sum()/max(anchor.sum(),1)*100)]
 print(threshold,'n=',anchor.sum(),outputs)
 b=d.EPCAM>0
 pp=d.loc[anchor & b];nn=d.loc[(~anchor) & b]
 for gene in ['HRH2','CCKBR','CHRM3','KCNE2']:
  a=(pp[gene]>0).sum();aa=len(pp)-a;c=(nn[gene]>0).sum();cc=len(nn)-c
  odds,p=stats.fisher_exact([[a,aa],[c,cc]])
  rows.append({'anchor':threshold,'gene':gene,'anchor_n':len(pp),'anchor_pos':a,'other_EPCAM_n':len(nn),'other_EPCAM_pos':c,'OR':odds,'two_sided_p':p})
 print(threshold,'EPCAM positive',b.sum(),'overlap',int((b&anchor).sum()))
 print(threshold,'median UMI anchor',np.median(depth[anchor]),'other',np.median(depth[~anchor & b]),'medians HRH2+ other',np.median(depth[(d.HRH2>0)&b&(anchor==0)]))
for g in ['HRH2','CCKBR']:
 print('joint marker counts',g,[(h,int(((d[g]>0)&(d[h]>0)&(d.ATP4A>0)).sum())) for h in ['HRH2','CCKBR','CHRM3']])
print('high depth sensitivity')
for threshold in [10,20,30]:
 a=anch>=threshold;b=(d.ATP4A+d.ATP4B==0)&(d.EPCAM>0)
 print(threshold,a.sum(),(d.loc[a,'HRH2']>0).mean(),(d.loc[a,'CCKBR']>0).mean(),(d.loc[a,'CHRM3']>0).mean(),(d.loc[a,'KCNE2']>0).mean(),len(d[b]),(d.loc[b,'HRH2']>0).mean(),(d.loc[b,'CCKBR']>0).mean(),(d.loc[b,'CHRM3']>0).mean(),(d.loc[b,'KCNE2']>0).mean())
pd.DataFrame(rows).to_csv(root/'analysis/tables/GSE302888_odds_ratios.tsv',sep='\t',index=False)

# Depth-matched sensitivity comparison (normal stomach, EPCAM-positive non-pump barcodes)
a=anch>=5
b=((d.ATP4A+d.ATP4B)==0)&(d.EPCAM>0)&(depth>=np.median(depth[a]))
print('DEPTH MATCHED threshold',np.median(depth[a]),'n',sum(a),sum(b))
for g in ['HRH2','CCKBR','CHRM3','KCNE2']:
 a_pos=sum(d.loc[a,g]>0);b_pos=sum(d.loc[b,g]>0)
 print(g,a_pos,sum(a),b_pos,sum(b),stats.fisher_exact([[a_pos,sum(a)-a_pos],[b_pos,sum(b)-b_pos]]))
