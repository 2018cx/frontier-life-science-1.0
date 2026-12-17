import pandas as pd,numpy as np,scipy.stats as ss
from pathlib import Path
from openpyxl import load_workbook
w=load_workbook('raw/pep.xlsx',read_only=True);A=list(w['Raw-Allopurinol'].values);B=list(w['Enzyme Blanks'].values)
print('table metadata',[r for r in w['Table of Contents'].values if r[0] in [6,7]]);print('condition grid',A[0],A[13]);print([row[:4] for row in B[3:9]])
# Use raw wells only, not reported averages or fits.
x=np.array(A[0][1:],float);xb=np.array(A[13][1:],float);print('label ratio',x/xb)
ctrl,small=[np.array([v[1:4] for v in B[j:j+3]],float).mean(1) for j in [3,6]];a,b=[np.array([v[1:] for v in A[j:j+9]],float).reshape(3,3,len(x)).mean(1) for j in [1,14]];span=ctrl-small
net=a-b; inhibition=100*(1-net/span[:,None]);print('reference span',span,'rank r by set', [ss.spearmanr(x,y).statistic for y in net]);
df=pd.DataFrame(dict(conc=x,raw=a.mean(0),blank=b.mean(0),net=net.mean(0),effect=inhibition.mean(0),sd=inhibition.std(axis=0,ddof=1),first=inhibition[0],second=inhibition[1],third=inhibition[2]));print(df.round(5).to_string(index=False));df.to_csv('tables/assay.tsv',sep='\t',index=False)
print('uncorrected raw A at 0.01 minus 15:',a[:,0]-a[:,4]);print('vs own lowest col, decline at 15',100*(1-net[:,4]/net[:,0]));print('raw A at 1000 minus 15',a[:,-1]-a[:,4]);print('blank concentration overlap if literal',set(x)&set(xb));
for c in sorted(set(x)&set(xb)):
 print('same-label residual',c,(a[:,np.where(x==c)[0][0]]-b[:,np.where(xb==c)[0][0]]).mean())
