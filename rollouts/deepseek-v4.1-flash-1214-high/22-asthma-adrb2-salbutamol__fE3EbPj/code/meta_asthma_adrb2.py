import gzip,numpy as np,json
from scipy import stats
from statsmodels.stats.multitest import multipletests
sets=[]
for gse,f,off in [('GSE119578','/app/analysis/data/GSE119578_count.gz',6),('GSE119579','/app/analysis/data/GSE119579_count.gz',7)]:
 with gzip.open(f'/app/analysis/data/{gse}_series_matrix.txt.gz','rt') as z:
  for l in z:
   if l.startswith('!Sample_characteristics_ch1') and 'disease:' in l: dis=np.array([x.split('disease:')[1].strip('"').strip() for x in l.rstrip().split('\t')[1:]])
 with gzip.open(f,'rt') as h:
  h.readline(); vals={}
  for l in h:
   a=l.rstrip('\n').split('\t'); g=a[5]
   if g not in vals: vals[g]=np.array([float(x) for x in a[off:]])
 sets.append((gse,dis,vals))
common=set(sets[0][2])&set(sets[1][2]); rows=[]
for g in common:
 ds=[]
 for gse,dis,vals in sets:
  v=np.log2(vals[g]+0.1); x=v[dis=='Asthmatic']; y=v[dis=='Nonasthmatic']
  if len(x)<2 or len(y)<2: continue
  diff=x.mean()-y.mean(); var=x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y)
  if var>1e-12: ds.append((diff,var))
 if len(ds)==2:
  w=np.array([1/d[1] for d in ds]); beta=np.sum(w*np.array([d[0] for d in ds]))/w.sum(); se=np.sqrt(1/w.sum())
  z=beta/se; p=2*stats.norm.sf(abs(z))
  rows.append((g,beta,se,z,p,ds[0][0],ds[1][0]))
rows.sort(key=lambda x:x[4]); q=multipletests([r[4] for r in rows],method='fdr_bh')[1]
print('common genes',len(common),'meta-tested',len(rows),'p<0.05',sum(r[4]<.05 for r in rows),'FDR<0.05',sum(x<.05 for x in q))
for i,r in enumerate(rows[:15]): print(r,'FDR',q[i])
qmap={r[0]:q[i] for i,r in enumerate(rows)}
print('\ncontrols')
for g in ['ADRB2','ADRB1','ADRB3','CHRM3','ADRA1A','ADRA1B','ADRA1D','RGS2','PDE4D']:
 z=[(rows[i],q[i]) for i in range(len(rows)) if rows[i][0]==g]
 print(g,z)
controls={}
for g in ['ADRB2','ADRB1','ADRB3','CHRM3','ADRA1A','ADRA1B','ADRA1D','RGS2','PDE4D']:
 controls[g]=[]
 for i,r in enumerate(rows):
  if r[0]==g:
   controls[g].append({'beta':float(r[1]),'se':float(r[2]),'z':float(r[3]),'p':float(r[4]),'study_diffs':[float(r[5]),float(r[6])],'fdr':float(q[i])})
json.dump({'tested':len(rows),'p05':int(sum(r[4]<.05 for r in rows)),'fdr05':int(sum(x<.05 for x in q)),'controls':controls,'top':[{'gene':r[0],'beta':float(r[1]),'se':float(r[2]),'p':float(r[4]),'fdr':float(qmap[r[0]])} for i,r in enumerate(rows[:50])]},open('/app/analysis/output/asthma_meta_adrb2.json','w'),indent=2)
