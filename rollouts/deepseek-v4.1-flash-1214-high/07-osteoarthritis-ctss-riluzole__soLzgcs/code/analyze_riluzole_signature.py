import pandas as pd,gzip,numpy as np
from scipy import stats
D='/app/data/geo/';O='/app/analysis/out/'
# GSE162510 primary OA chondrocytes, 10 patients, 6 conditions; test IL1 vs IL1+Ze14, control vs Ze14
z=pd.read_csv(D+'GSE162510_RawCounts_Star_20180227.txt.gz',sep='\t',index_col=0)
# labels 1 control,2 Ze14 10%,3 Ze14 20%,4 IL1,5 IL1+Ze14 10,6 IL1+Ze14 20
# CP10k smart log
norm=np.log1p(z.div(z.sum(0),axis=1)*1e4)
cs=sorted(norm.columns,key=lambda x:(x.split('-')[1],int(x[-1])))
arr=norm[cs].values; ngenes=arr.shape[0]; G=arr.reshape(ngenes,10,6)
idx={g:z.index.get_loc(g) for g in z.index}
def paired(set1,set2):
 # pair by patient (columns sorted)
 a=norm[[c for c in norm.columns if int(c[-1]) in set1]].values
 b=norm[[c for c in norm.columns if int(c[-1]) in set2]].values
 # handle 60 columns, split patient chunks
 # reorder into 10x6 and take by suffix
 return G[:,:,set1].mean(2),G[:,:,set2].mean(2)
for label,s1,s2 in [('IL1 vs ctrl',[3],[0]),('IL1+Ze10 vs IL1',[4],[3]),('IL1+Ze20 vs IL1',[5],[3]),('Ze10 vs ctrl',[1],[0]),('Ze20 vs ctrl',[2],[0])]:
 A,B=paired(s1,s2)
 # paired t across patients per gene
 diff=B-A
 t,p=stats.ttest_1samp(diff,0,axis=1,nan_policy='omit')
 mi=np.argmin(np.abs(diff).sum(1))
 print('\n',label,'comparison used',a.shape if False else '')
 for g in ['CTSS','CTSB','CTSD','CTSK','LGMN','MMP13','MMP3','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','IL1B','IL6','PTGS2','NOS2','GPX4','SLC7A11','AKT1']:
  if g in z.index:
   i=z.index.get_loc(g); print(g,'delta',round(float(diff[i].mean()),3),f'p={p[i]:.2g}')
