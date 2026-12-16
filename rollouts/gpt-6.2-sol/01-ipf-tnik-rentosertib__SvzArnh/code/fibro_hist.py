from pathlib import Path
import gzip,csv,re,tarfile,itertools
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
D=Path('/app/data');T=Path('/app/analysis/tables'); genes=['TNIK','COL1A1','COL3A1','POSTN','ACTA2','CTHRC1','FN1']
A=pd.read_table(D/'GSE136831.genes.gz'); ens=A.drop_duplicates('HGNC_EnsemblAlt_GeneID').set_index('HGNC_EnsemblAlt_GeneID').Ensembl_GeneID.loc[genes].to_dict()
def meta(f):
 fields={}
 for x in csv.reader(gzip.open(D/f,'rt'),delimiter='\t'):
  if not x:continue
  if x[0]=='!Sample_geo_accession':fields['acc']=x[1:]
  if x[0]=='!Sample_title':fields['title']=x[1:]
  if x[0]=='!Sample_characteristics_ch1' and ': ' in x[1]:fields[x[1].split(': ',1)[0]]=[a.split(': ',1)[-1] for a in x[1:]]
  if x[0]=='!series_matrix_table_begin':break
 return pd.DataFrame(fields)
def lcpm(C,keys):
 X=C.loc[[keys[g] for g in genes]]; X.index=genes
 E=np.log2(1e6*X.div(C.sum(axis=0))+0.5).T
 return E
def stat(diff):
 a=np.asarray(diff,dtype=float); mean=a.mean(); ci=stats.t.interval(.95,len(a)-1,loc=mean,scale=stats.sem(a));
 p=np.mean([abs(np.mean(a*s))>=abs(mean)-1e-10 for s in itertools.product([-1,1],repeat=len(a))]);return np.round([mean,*ci,p],4).tolist()
def ind(a,b):
 a,b=map(np.asarray,(a,b)); se=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b));k=stats.ttest_ind(a,b,equal_var=False); mean=np.mean(a)-np.mean(b); return np.round([mean,*stats.t.interval(.95,k.df,loc=mean,scale=se),k.pvalue],4).tolist()
C=pd.read_table(D/'GSE130983.counts.gz',index_col=0).drop(columns=['Geneid','Length']); assert set(C.columns)==set(meta('GSE130983.meta.gz').title)
E=lcpm(C,ens); idx=E.index.str.extract(r'^(.*?)[_-](BSL|TGFB|IL11)_S\d+$'); E.index=pd.MultiIndex.from_frame(idx.rename(columns={0:'donor',1:'tx'})); W=E.unstack('tx'); print('GSE130983 paired donors mean difference, CI, exact sign-flip p:')
for tx in ['TGFB','IL11']:
 for g in genes:
  delta=W[g][tx]-W[g]['BSL']; print(tx,g,np.round(delta.values,3),stat(delta))
E.to_csv(T/'GSE130983_lcpm.tsv',sep='\t');
m=meta('GSE178518.matrix.gz').set_index('title'); C=pd.read_table(D/'GSE178518_raw_data.txt.gz',index_col=0); assert set(m.index)==set(C.columns); E=lcpm(C,ens).join(m); E.to_csv(T/'GSE178518_lcpm.tsv',sep='\t'); E=E[E.inhibitor=='Vehicle A']; print('GSE178518 TGFb vs Media and vs Vehicle B within Vehicle A, n wells (donor replication unverified):');
for g in genes:
 print(g,E.groupby('stimulation')[g].mean().round(3).to_dict(),ind(E[E.stimulation=='TGFb'][g],E[E.stimulation=='Media'][g]),ind(E[E.stimulation=='TGFb'][g],E[E.stimulation=='Vehicle B'][g]))
C=pd.read_table(D/'GSE130348.counts.gz',index_col=0); E=lcpm(C,{g:g for g in genes}); print('GSE130348 single adult donor NULL plasmid TGF vs vehicle', (E.loc[['BT24','BT48']].to_numpy()-E.loc[['B24','B48']]).round(3));
# GSE272972: non-targeting only tests activation response, not TNIK causality.
m=meta('GSE272972.meta.gz').set_index('acc'); rs={}
with tarfile.open(D/'GSE272972.tar') as tf:
 for member in tf.getmembers():
  key=member.name.split('_')[0]; assert key in m.index
  with gzip.open(tf.extractfile(member),'rt') as f:rs[key]=pd.read_table(f,index_col=0).iloc[:,0]
C=pd.DataFrame(rs); E=lcpm(C,dict(zip(genes,[23043,1277,1281,10631,59,115908,2335]))).join(m); E.to_csv(T/'GSE272972_lcpm.tsv',sep='\t'); E=E[E.title.str.startswith('CRISPR control')]; print('GSE272972 non-targeting guide, TGF beta1 minus untreated well logCPM means', (E.iloc[3:6][genes].mean()-E.iloc[:3][genes].mean()).round(3).to_dict());
# Culture observations: only non-overlapping groups from the count archive.
cs=[pd.read_csv(D/f'GSE185492_rawcounts_{z}.csv.gz',index_col=0) for z in ['CTR','IPF']];C=pd.concat(cs,axis=1); C.columns=C.columns.str.replace('_sorted.bam','',regex=False); E=lcpm(C,ens); m=meta('GSE185492.matrix.gz').set_index('title');assert set(E.index)==set(m.index); E=E.join(m); tmp=E.index.str.split('_',expand=True); E['dx']=tmp.get_level_values(0); E['region']=tmp.get_level_values(1); E['id']=E.dx+tmp.get_level_values(2); E.to_csv(T/'GSE185492_lcpm.tsv',sep='\t'); print('GSE185492 TNIK and COL1A1 donor-avg IPF minus control, paired basal minus apex in IPF by coded suffix:');
for g in ['TNIK','COL1A1']:
 q=E.groupby(['dx','id'])[g].mean(); w=E[E.dx=='IPF'].pivot(index='id',columns='region',values=g); print(g,ind(q.loc['IPF'],q.loc['CTR']),stat(w.Base-w.Apex));
# Independent bulk RNA-seq; accession has only diagnosis, donor inferred from prefix.
m=meta('hist_meta.gz').set_index('acc'); C=pd.read_table(D/'hist.gz',index_col=0,low_memory=False); assert set(m.index)<=set(C.columns); E=np.log2(C.loc[genes,m.index].astype(float)+0.1).T; E['ECM']=(E[genes[1:]]-E[genes[1:]].mean()).div(E[genes[1:]].std()).mean(axis=1); E=E.join(m); E['donor']=E.title.str.split('.',regex=False).str[0]; assert E.groupby('donor')['disease state'].nunique().max()==1;print('GSE124685 regions/donors',E.groupby('disease state').agg(n=('donor','size'),nd=('donor','nunique'))); G=E.groupby(['disease state','donor'])[genes+['ECM']].mean(); print('GSE124685 donor mean disease contrasts, mean CI p',[ (g,ind(G.loc['IPF'][g],G.loc['healthy donor'][g])) for g in ('TNIK','ECM')]);
E.to_csv(T/'GSE124685_regions.tsv',sep='\t'); I=E[E['disease state']=='IPF'].copy(); I['TNIK_within']=I.TNIK-I.groupby('donor').TNIK.transform('mean'); I['ECM_within']=I.ECM-I.groupby('donor').ECM.transform('mean'); X=I.TNIK_within.to_numpy();Y=I.ECM_within.to_numpy(); obs=np.sum(X*Y)/np.sum(X**2); rng=np.random.default_rng(1021); groups=[np.where(I.donor==j)[0] for j in I.donor.unique()]; sims=[]
for i in range(9999):
 y=Y.copy()
 for ids in groups:y[ids]=rng.permutation(y[ids])
 sims.append(np.sum(X*y)/np.sum(X**2))
print('GSE124685 within-IPF donor ECM proxy',obs,(1+np.sum(np.abs(sims)>=abs(obs)))/(len(sims)+1));
