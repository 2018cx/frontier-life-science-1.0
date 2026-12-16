import pandas as pd,numpy as np
from scipy import stats
f='/app/analysis/GSE195568_matrix.txt.gz'; df=pd.read_csv(f,sep='\t')
# controls: all Met5A non-palbo (Met5A, Met5A_ctrl_1), MPM ctrl columns
normal=['Met5A','Met5A_ctrl_1']
mpm=[c for c in df.columns[2:] if '_ctrl_' in c and not c.startswith('Met5A')]
print('normal',normal,'mpm',mpm)
rows=[]
for gene in ['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','CDC20','CCNB1','CCNA2','CDKN1A','AURKA','CDK2']:
 r=df[df['Gene-Name']==gene]
 if len(r)==0: continue
 x=r.iloc[0][normal+mpm].astype(float)
 a=x[normal].values; b=x[mpm].values
 rows.append(dict(gene=gene,normal_mean=a.mean(),normal_sd=a.std(ddof=1),mpm_mean=b.mean(),mpm_sd=b.std(ddof=1),log2_ratio=np.log2((b.mean()+0.5)/(a.mean()+0.5)),normal_vals=';'.join(map(str,a)),mpm_vals=';'.join(map(str,b))))
 print('\n',gene,'normal',a,'MPM mean',b.mean(),'median',np.median(b),'log2 ratio',np.log2((b.mean()+.5)/(a.mean()+.5)))
 print('welch',stats.ttest_ind(b,a,equal_var=False),'mwu',stats.mannwhitneyu(b,a,alternative='two-sided'))
pd.DataFrame(rows).to_csv('/app/analysis/gse195568_bub1_summary.csv',index=False)
