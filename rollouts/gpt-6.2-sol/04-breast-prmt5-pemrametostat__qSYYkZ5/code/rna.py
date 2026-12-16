from pathlib import Path
import gzip,tarfile,re
import numpy as np,pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import spearmanr
D=Path('/app/data/raw'); T=Path('/app/analysis/tables')
ref=pd.read_csv(D/'refseqLink.gz.fresh',compression='gzip',sep='\t',header=None,usecols=[0,2,6],names=['acc','symbol','entrez'],dtype=str).dropna(); ref['acc']=ref.acc.str.split('.').str[0]; ref=ref.drop_duplicates(); dup=ref.groupby('acc').entrez.nunique(); ref=ref[ref.acc.isin(dup[dup==1].index)].drop_duplicates('acc').set_index('acc'); sym=ref.drop_duplicates('entrez').set_index('entrez').symbol
out={}
for gse,levels in [(236498,['WT','RBKO']),(236499,['siNG','siPRMT5'])]:
 r=[]; tags=[]
 with tarfile.open(D/f'GSE{gse}_ftp.tar') as t:
  for x in sorted(t.getmembers(),key=lambda x:x.name):
   if not x.isfile(): continue
   fields=x.name.split('_'); name=fields[0]; line=fields[1]; cond=(re.sub('[0-9]+$','',fields[2]) if gse==236498 else ('siPRMT5' if fields[3]=='siPRMT5' else 'siNG')); 
   z=pd.read_csv(gzip.open(t.extractfile(x)),sep='\t',header=None,index_col=0); z=z[~z.index.str.startswith('N_')]; z.index=z.index.str.split('.').str[0]; print(gse,name,line,cond,'sum unstranded,stranded-forward,stranded-reverse',z.sum().to_list());
   # use unstranded counts, avoiding choosing an orientation retrospectively
   c=z.iloc[:,0].to_frame(name).join(ref[['entrez']]); r.append(c.groupby('entrez')[name].sum());tags.append((name,line,cond))
 counts=pd.concat(r,axis=1).fillna(0).astype(int).T;meta=pd.DataFrame(tags,columns=['sample','line','condition']).set_index('sample'); print(gse,'mapped Entrez',counts.shape[1]);
 for line,d in meta.groupby('line'):
  C=counts.loc[d.index]; C=C.loc[:,(C>=10).sum()>=3];
  dds=DeseqDataSet(counts=C,metadata=d,design='~condition',refit_cooks=False,n_cpus=1,quiet=True); dds.deseq2();
  st=DeseqStats(dds,contrast=['condition',levels[1],levels[0]],n_cpus=1,quiet=True,cooks_filter=False); st.summary(); q=st.results_df.join(sym);q.to_csv(T/f'GSE{gse}_{line}_DE.csv'); out[(gse,line)]=q
  print(gse,line,'tested/FDR .05',len(q),(q.padj<.05).sum());print(q[q.symbol.isin(['PRMT5','RB1','ESR1','MKI67','WDR77','E2F1','PCNA','MTAP'])][['symbol','baseMean','log2FoldChange','lfcSE','padj']].round(5).to_string());
for g in [236498,236499]:
 a=out[(g,'MCF-7')];b=out[(g,'T47D')];q=a[['log2FoldChange','padj']].join(b[['log2FoldChange','padj']],lsuffix='_mcf',rsuffix='_t47d').dropna(); f=(q.padj_mcf<.05)&(q.padj_t47d<.05); 
 print(g,'shared tested, both FDR<.05, concordant of those, all Spearman',len(q),sum(f),sum(q.loc[f].log2FoldChange_mcf*q.loc[f].log2FoldChange_t47d>0),spearmanr(q.log2FoldChange_mcf,q.log2FoldChange_t47d).statistic)
