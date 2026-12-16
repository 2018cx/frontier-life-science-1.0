import glob,gzip,numpy as np,pandas as pd,os
from scipy.io import mmread
cat='MMP1 MMP3 MMP13 ADAMTS4 ADAMTS5'.split();cart='COL2A1 ACAN SOX9 COMP COL9A1'.split();imm='PTPRC LST1 TYROBP CD68 FCER1G'.split();genes=cat+cart+imm+' CTSS CTSB CTSK CTSD GAPDH RPLP0 COL1A1 COL10A1 PRG4 IL6 CXCL8'.split()
def get(g,x):
 print('missing',set(genes)-set(g),flush=True);d=pd.DataFrame(x[g.get_indexer(genes)].T,columns=genes);d['umi']=x.sum(0);d['ng']=(x>0).sum(0);d['mt']=x[g.str.startswith('MT-')].sum(0)/np.maximum(1,d.umi);return d
if not os.path.exists('stage.csv'):
 a=pd.read_csv(glob.glob('GSE104*UMI*')[0],sep='\t',index_col=0,dtype={}).groupby(level=0).sum();print(a.shape,a.columns.is_unique)
 d=get(a.index,a.values);d.index=a.columns;d=d.join(pd.read_excel(glob.glob('webGSE104*xlsx')[0],index_col=0));d['id']=d.index.str.split('_').str[0];d['stage']=d.index.str.extract('_S(\\d)')[0].values;print(d.groupby('Cluster').agg({'umi':'median','CTSS':['sum','mean','max'],'ng':'median','mt':'mean'}));d.to_csv('stage.csv')
for f in sorted(glob.glob('GSM52*mtx.gz')):
 name=f.split('_')[1];g=pd.Index(pd.read_csv(f.replace('matrix.mtx','features.tsv'),sep='\t',header=None)[1]);idx=np.array([list(g).index(i) for i in genes]);h=gzip.open(f);next(h);next(h);nr,nc,nnz=map(int,next(h).split());n=1000
 if os.path.exists(name+'.csv'):continue
 buf=[]
 while True:
  b=h.read(4000000)+h.readline();buf.append(b)
  if int(b.splitlines()[-1].split()[1])>n:break
 r,c,v=np.fromstring(b''.join(buf).decode(),dtype=np.int32,sep=' ').reshape(-1,3).T;end=np.searchsorted(c,n+1);r,c,v=r[:end]-1,c[:end]-1,v[:end];assert (np.diff(c)>=0).all()
 from scipy.sparse import coo_matrix
 x=coo_matrix((v,(r,c)),shape=(nr,n)).tocsr();d=pd.DataFrame(x[idx].toarray().T,columns=genes);d['umi']=x.sum(0).A1;d['ng']=x.getnnz(0);d['mt']=x[g.str.startswith('MT-')].sum(0).A1/d.umi;d['id']=name;d.to_csv(name+'.csv');print(name,d.CTSS.sum(),d.umi.median(),flush=True)
