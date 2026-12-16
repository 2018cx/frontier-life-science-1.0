import rdata,glob,gzip,os,scipy.sparse as sp,pandas as pd,numpy as np
f=next(iter(glob.glob('*RDS.gz')+glob.glob('tg.rds.gz')));print(f,gzip.open(f).read(25),flush=True)
meta=pd.read_csv(glob.glob('GSE*meta*')[0]).set_index('V1');x=rdata.read_rds(gzip.open(f,"rb"));print(type(x),vars(x).keys(),flush=True)
mat=sp.csc_matrix((x.x,x.i,x.p),shape=tuple(x.Dim));g,c=x.Dimnames;print(mat.shape,g[:5],c[:5],len(set(c)&set(meta.index)));m=meta.loc[c].copy();print('total matches',np.mean(mat.sum(0).A1==m.nCount_RNA));
for gene in 'HRH1 HRH2 HRH3 HRH4 TRPV1 SCN10A SNAP25 PECAM1'.split():
 if gene in g:m[gene]=mat[list(g).index(gene)].toarray().ravel()
print(m.columns);m.to_csv('tgCells.tsv',sep='\t');m['positive']=m.HRH1>0;print(m.groupby(['class','donor']).positive.agg(['size','sum']));print(m.groupby('subtype').positive.agg(['size','sum']));print((m.iloc[:,9:-1]>0).groupby(m['class']).sum());print(m.loc[m.positive].groupby('class')[['TRPV1','SCN10A','SNAP25','PECAM1']].agg(lambda z: (z>0).sum()))
