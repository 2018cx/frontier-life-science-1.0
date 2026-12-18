import pandas as pd,gzip,requests,re,numpy as np
from scipy import stats
D='/app/data/geo/';O='/app/analysis/out/'
# disease labels
with gzip.open(D+'GSE207881_series_matrix.txt.gz','rt',errors='ignore') as h:
 for l in h:
  if l.startswith('!Sample_title'): titles=[x.strip().strip('"') for x in l.strip().split('\t')[1:]]
  if l.startswith('!Sample_characteristics_ch1'):
   vals=[x.strip().strip('"') for x in l.strip().split('\t')[1:]]
   if vals and vals[0].startswith('disease:'): disease=[x.split(':',1)[1].strip() for x in vals]
z=pd.read_csv(D+'GSE207881_processed_data-revised.txt.gz',sep='\t',index_col=0)
print('shape',z.shape,'labels',len(disease),pd.Series(disease).value_counts().to_dict())
# map symbols to ensembl
symbols=['CTSS','CTSB','CTSD','CTSK','LGMN','ACP5','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','IL6','PTGS2','NOS2','GPX4','CD68','PTPRC']
mp={}
for g in symbols:
 q=requests.get('https://mygene.info/v3/query',params={'q':'symbol:'+g,'species':'human','fields':'symbol,ensembl.gene','size':10},timeout=30).json().get('hits',[])
 for h in q:
  e=h.get('ensembl',{}); es=[e.get('gene')] if isinstance(e,dict) else [x.get('gene') for x in e]
  for en in es:
   if en in z.index: mp[g]=en
print('mapped',mp)
# expression is already log-like (0..~10). naive label compare warn unbalanced
r=[]
for g,en in mp.items():
 a=z.loc[en][[d=='osteoarthritic human cartilage' for d in disease]].values
 n=z.loc[en][[d=='healthy human cartilage' for d in disease]].values
 r.append([g,len(a),len(n),a.mean(),n.mean(),stats.mannwhitneyu(a,n).pvalue])
print(pd.DataFrame(r,columns=['gene','n_OA','n_N','mean_OA','mean_N','p']).to_string(index=False))
print('total genes in matrix',len(z))
# global standardized z across genes not available but compare OA mixed: dominance
