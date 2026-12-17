from pathlib import Path
import os,sys,zipfile,csv,re
os.chdir(Path(__file__).resolve().parent)
import numpy as np,pandas as pd,scipy.stats as st
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests
raw=pd.read_excel('GSE254742_raw_counts.xlsx',index_col=0);print('raw',raw.shape)
meta=list(csv.reader(open('GSE254742.meta'),delimiter='\t'))
info=pd.DataFrame({'title':meta[0][1:],'gsm':meta[1][1:]},index=raw.columns);info['dose']=info.title.str.extract('(\\d+) µM',expand=False).fillna(0).astype(int);info['block']=info.title.str[-1];info['trt']='d'+info.dose.astype(str)
print('sample characteristics',[a[1] for a in meta if a[0]=='!Sample_characteristics_ch1' and len(set(a[1:]))==1]);print(info)
ref=pd.read_csv('check0',compression='gzip',sep='\t',index_col=0);ids=raw.index[(raw.min(axis=1)>=20)&raw.index.isin(ref.index)]
def center(x):
 y=np.log2(1+x.loc[ids]);return y.sub(y.mean(axis=1),axis=0).T
cross=pd.DataFrame(np.corrcoef(center(raw),center(ref))[:12,12:],index=info.gsm,columns=ref.columns);print('centered log counts concordance',len(ids),cross.idxmax().eq(ref.columns).sum(),len(ref.columns),cross.max().min(),set(info.gsm)-set(ref.columns));cross.to_csv('tables/verifyids.csv');assert cross.idxmax().eq(ref.columns).all()
genes=pd.read_csv(zipfile.ZipFile('fpkm.zip').open('rows-genes.csv')).dropna(subset=['gene_entrez_id']).drop_duplicates('gene_entrez_id').set_index('gene_entrez_id').gene_symbol
genes.index=genes.index.astype('int64').astype(str)
focus='MAPT PDE5A PRKG1 PRKG2 VASP GSK3B CDK5 PPP2CA SNAP25 SYT1 RBFOX3 DDIT3 HSPA5 ATF4 HMOX1'.split()
counts=raw.loc[(raw>=10).sum(axis=1)>=4].T;counts.columns=counts.columns.astype(str)
print('gene filter',counts.shape,'library range',raw.sum().min(),raw.sum().max());print('raw',raw.loc[[4137,8654]].to_string())
dds=DeseqDataSet(counts=counts,metadata=info,design='~block+trt',n_cpus=2,quiet=True,refit_cooks=False);dds.deseq2();print(dds.obsm['design_matrix'].columns)
norm=pd.DataFrame(dds.layers['normed_counts'],index=info.index,columns=counts.columns);norm.columns=norm.columns.map(genes);print(norm[focus].round(2).T.to_string());norm[focus].join(info).to_csv('tables/neuron_norm.csv');
allr=[]
for dose in [10,25,50,75,100]:
 obj=DeseqStats(dds,contrast=['trt','d'+str(dose),'d0'],independent_filter=False,cooks_filter=False,quiet=True,n_cpus=2);obj.summary();r=obj.results_df.copy();r['gene']=r.index.map(genes);r['dose']=dose;allr.append(r)
r=pd.concat(allr);r['joint_q']=multipletests(r.pvalue.fillna(1),method='fdr_bh')[1];r['lower']=r.log2FoldChange-1.96*r.lfcSE;r['upper']=r.log2FoldChange+1.96*r.lfcSE;r.to_csv('tables/drugfull.csv.gz');print('n all contrasts',len(r),'q<.05 counts');print((r.joint_q<.05).groupby(r.dose).sum());print(r.loc[r.gene.isin(['MAPT','PDE5A','PRKG1','GSK3B','CDK5','PPP2CA']),['gene','dose','log2FoldChange','lower','upper','pvalue','joint_q']].to_string());print('log2FC controls');print(r[r.gene.isin(focus)].pivot(index='gene',columns='dose',values='log2FoldChange').round(2));print('q controls');print(r[r.gene.isin(focus)].pivot(index='gene',columns='dose',values='joint_q').round(4));
for g in ['MAPT','PDE5A']:
 print(g,'within-series fold ratios',norm[g].values.reshape(2,6)/norm[g].values.reshape(2,6)[:,[0]])
