import pandas as pd,numpy as np
from scipy import stats
p='/app/analysis/GSE268606_FPKM.xlsx'
df=pd.read_excel(p)
df.columns=['gene']+list(df.columns[1:])
df=df.dropna(subset=['gene']); df['gene']=df['gene'].astype(str).str.strip()
ctrl=[c for c in df.columns if c.startswith('DRGs_Untreated_')]
pge2=[c for c in df.columns if c.startswith('DRGs_PGE2_Treated_')]
X=np.log2(df[ctrl+pge2].astype(float).values+0.1)
a=X[:,:len(ctrl)]; b=X[:,len(ctrl):]
t=stats.ttest_ind(b,a,axis=1,equal_var=False)
delta=b.mean(1)-a.mean(1)
# BH FDR
pval=np.nan_to_num(t.pvalue,nan=1.0)
o=np.argsort(pval); ranks=np.empty_like(o); ranks[o]=np.arange(1,len(pval)+1)
q=pval*len(pval)/ranks; qo=np.empty_like(q); qo[o]=np.minimum.accumulate(q[o][::-1])[::-1]; q=np.clip(qo,0,1)
out=pd.DataFrame({'gene':df.gene,'log2FC':delta,'p':pval,'q':q})
out.to_csv('/app/analysis/GSE268606_PGE2_vs_control_allgenes.csv',index=False)
print('n genes',len(out),'n |log2FC|>0.5 & q<0.05:',((out.q<0.05)&(out.log2FC.abs()>0.5)).sum())
print('\nTop 20 by q:')
print(out.sort_values('q').head(20).to_string(index=False))
print('\nSelected nociceptor/development genes:')
sel=['Scn9a','Scn10a','Scn11a','Trpv1','Trpa1','Trpm8','Calca','Tac1','Ngf','Ntrk1','Cacna2d1','Cacna2d2','Ptgs1','Ptgs2','Ptger2','Ptger4','Bdnf','Nefh','Nefm','P2rx3','S100b','Gap43','Ncam1','Cntnap2']
print(out[out.gene.isin(sel)].sort_values('gene').to_string(index=False))
