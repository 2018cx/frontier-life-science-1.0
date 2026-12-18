import tarfile,gzip,io,json,pandas as pd,numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import requests
mapping={}
try:
 j=requests.get('https://rest.uniprot.org/uniprotkb/Q9UKE5.json',timeout=20).json()
 print('target from uniprot',j['genes'])
except:pass
# identifiers already checked in platform annotation; fetch no conclusion-bearing source
r=requests.get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272972/suppl/filelist.txt',timeout=8)
print('archive available bytes expected',len(r.content))
ids={'TNIK':23043,'COL1A1':1277,'COL3A1':1281,'ACTA2':59,'CCN2':1490,'CTGF':1490,'CTHRC1':51597,'LUM':4069,'COL1A2':1278,'ELN':2006,'FAP':2191,'POSTN':10631,'THY1':7070,'SERPINE1':5054,'TGFB1':7040,'GAPDH':2597,'MAP4K1':11184,'MAP4K2':5871,'MAP4K3':8491,'MAP4K4':9448,'MAP4K5':11183,'TAOK1':57551,'TAOK2':9344,'TAOK3':51347}
counts={};libs={}
with tarfile.open('analysis/data/GSE272972_RAW.tar') as t:
 for m in t.getmembers():
  if not m.isfile():continue
  name=m.name.split('/')[-1];sample=name.split('_',1)[1].replace('.tabular.gz','')
  df=pd.read_csv(io.TextIOWrapper(gzip.GzipFile(fileobj=t.extractfile(m))),sep='\t',usecols=[0,1])
  lib=df.iloc[:,1].sum();libs[sample]=lib
  counts[sample]={gene:float(df.set_index('Geneid').iloc[:,0].get(id,np.nan)) for gene,id in ids.items()}
  df.set_index('Geneid').iloc[:,0].to_frame(name=sample).to_csv('analysis/data/GSE272972_'+sample+'.csv.gz',compression='gzip')
x=pd.DataFrame(counts).T
x['library_count']=[libs[k] for k in x.index]
print('Lib sizes',x.library_count)
y=np.log2(1+1e6*x[list(ids)]/x.library_count.to_numpy()[:,None])
row=pd.DataFrame({'sample':x.index,'editing':[k.split('_')[0][2:] for k in x.index], 'treated':['T' in k.split('_')[1] for k in x.index]})
y['editing']=row.editing.values;y['treated']=row.treated.values
allres=[]
for group in ['CTRL','RPTOR','RICTOR']:
 for gene in ids:
  a=y[(y.editing==group)&(~y.treated)][gene];b=y[(y.editing==group)&(y.treated)][gene]
  allres.append({'group':group,'gene':gene,'control_mean':a.mean(),'treated_mean':b.mean(),'delta_log2cp1m':b.mean()-a.mean(),'welch_p':ttest_ind(b,a,equal_var=False).pvalue,'counts':b.tolist()})
r=pd.DataFrame(allres);r['q_within_editing']=multipletests(r.welch_p,method='fdr_bh')[1]
r.to_csv('analysis/results/GSE272972_counts_stats.csv',index=False)
print(r[r.gene=='TNIK'].to_string(index=False))
print(r[(r.group=='CTRL')&(r.gene.isin(['COL1A1','COL3A1','ACTA2','CTGF','CTHRC1','FAP','POSTN','SERPINE1','MAP4K4']))].to_string(index=False))
print('Control TNIK treated-control exact permutation two-sided')
a=y[(y.editing=='CTRL')&(~y.treated)].TNIK.to_numpy();b=y[(y.editing=='CTRL')&(y.treated)].TNIK.to_numpy()
from itertools import combinations
pool=np.r_[a,b];ad=[]
for idx in combinations(range(6),3):
 z=np.ones(6,dtype=bool);z[list(idx)]=False
 ad.append(pool[z].mean()-pool[list(idx)].mean())
obs=b.mean()-a.mean()
print('observed',obs,'all assignments',len(ad),'twosided',np.mean(np.abs(ad)>=abs(obs)-1e-14))
y.to_csv('analysis/results/GSE272972_log2CP1M.csv')
