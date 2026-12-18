import gzip,numpy as np,json
from scipy import stats
with gzip.open('/app/analysis/data/GSE58434_series_matrix.txt.gz','rt') as f:
 v={}
 for l in f:
  if l.startswith('!Sample_'):
   a=l.rstrip('\n').split('\t'); v.setdefault(a[0].lstrip('!'),[]).append([x.strip('"') for x in a[1:]])
t=v['Sample_title'][0]; n=len(t); m=[{'title':t[i]} for i in range(n)]
for arr in v['Sample_characteristics_ch1']:
 for i,x in enumerate(arr):
  k,z=x.split(':',1); m[i][k.strip().lower()]=z.strip()
mt={x['title']:x for x in m}
with gzip.open('/app/analysis/data/GSE58434_fpkm.gz','rt') as h:
 hdr=h.readline().rstrip('\n').split('\t'); cols=hdr[33:]
 for l in h:
  a=l.rstrip('\n').split('\t')
  if a[4]=='ADRB2':
   vals=np.array([float(x) for x in a[33:]]); pairs={}
   for j,c in enumerate(cols):
    mm=mt[c]; pairs.setdefault(mm['donor'],{})[mm['treatment']]=vals[j]
   d=[p for p in pairs.values() if 'Baseline' in p and 'Albuterol' in p]
   lfc=np.log2(np.array([p['Albuterol'] for p in d])+0.1)-np.log2(np.array([p['Baseline'] for p in d])+0.1)
   out={'n':len(d),'mean_log2fc':float(lfc.mean()),'median_log2fc':float(np.median(lfc)),'t':float(stats.ttest_1samp(lfc,0).statistic),'p':float(stats.ttest_1samp(lfc,0).pvalue),'n_up':int((lfc>0).sum()),'n_down':int((lfc<0).sum())}
   print(out); json.dump(out,open('/app/analysis/output/GSE58434_ADRB2_unfiltered.json','w'),indent=2); break
