import gzip,numpy as np,re
from scipy import stats

def load(p):
 with gzip.open(p,'rt',errors='replace') as f:ls=f.readlines()
 gsms=re.findall(r'"(GSM\d+)"',next(l for l in ls if l.startswith('!Sample_geo_accession')).rstrip())
 # extract NOS2 probe already based on 43696 probe id; for 63142 file includes same A_23_P502464 too?
 nos2=None
 for l in ls:
  if l.startswith('"A_23_P502464"'):nos2=np.array([float(x) for x in l.rstrip().split('\t')[1:]]);break
 return dict(zip(gsms,nos2)),ls
x,xl=load('/app/analysis/data/GSE43696_mat.gz');y,yl=load('/app/analysis/data/GSE63142_mat.gz')
# map via SDRF GSM to file IDs
import pandas as pd
for name,d,ls in [('43696',x,xl),('63142',y,yl)]:
 files={}
 for l in ls:
  if l.startswith('!Sample_supplementary_file'):
   for u in re.findall(r'(GSM\d+)_([^".]+)',l):
    files[u[0]]=u[1]
 print(name,len(files),list(files.items())[:3])
 if name=='43696':fx=files
 else:fy=files
ix={fx[g]:x[g] for g in fx};iy={fy[g]:y[g] for g in fy};common=set(ix)&set(iy);print('common file IDs',len(common),'43696',len(fx),'63142',len(fy),'union',len(set(fx.values())|set(fy.values())))
a=np.array([ix[i] for i in common]);b=np.array([iy[i] for i in common]);print('Pearson',stats.pearsonr(a,b),'Spearman',stats.spearmanr(a,b),'MAD',np.mean(abs(a-b)),'max',np.max(abs(a-b)),'frac within 1e-6',np.mean(abs(a-b)<1e-6))
