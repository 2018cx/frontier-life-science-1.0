import numpy as np,pandas as pd
from scipy.stats import fisher_exact
sac=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','TTK','CDC20','FZR1','AURKB','PLK1','NDC80','NUF2','SPC24','SPC25','KNL1','ZW10','ZWILCH','CENPE','KIF2C','TRIP13','CHEK1','ATR']
rows={}
with open('analysis/data/project_score2_binary.tsv') as f:
 h=f.readline().rstrip().split('\t');cols=h[3:]
 for line in f:
  a=line.rstrip().split('\t')
  if a[1] in sac:rows[a[1]]=np.array([int(x) for x in a[3:]])
b=rows['BUB1']; out=[]
for g in sac[1:]:
 x=rows[g];tab=[[int(((b==1)&(x==1)).sum()),int(((b==1)&(x==0)).sum())],[int(((b==0)&(x==1)).sum()),int(((b==0)&(x==0)).sum())]]
 o,p=fisher_exact(tab);out.append((g,tab[0][0],x.sum(),o,p,tab))
for x in sorted(out,key=lambda z:z[1],reverse=True):print(x[:5])
pd.DataFrame([(z[0],z[1],z[2],z[3],z[4]) for z in out],columns=['gene','both','gene_positive','odds_ratio','fisher_p']).to_csv('analysis/tables/bub1_sac_co_dependency.csv',index=False)
