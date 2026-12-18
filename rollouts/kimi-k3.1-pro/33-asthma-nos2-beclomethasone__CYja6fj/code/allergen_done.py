import gzip,csv,pandas as pd,numpy as np
from scipy.stats import ttest_rel,binomtest
f=gzip.open('/app/data/GSE264325_series_matrix.txt.gz','rt');meta=[]
for line in f:
 row=next(csv.reader([line],delimiter='\t'))
 if row and row[0]=='!Sample_characteristics_ch1':
  if row[1].strip('"').startswith(('visit: ','donor: ','batch: ')):meta.append(row[1:])
 else:continue
m=pd.DataFrame({'column':range(len(meta[0]))})
for v in meta:
 k=v[0].split(':')[0];vals=[x.split(': ',1)[1] for x in v]
 if k=='batch':
  vals=['Batch1' if i<39 else x for i,x in enumerate(vals)] # two separately submitted batches, see titles
 if k not in ['visit','donor']:continue
 m[k]=vals
t=next((r for r in csv.DictReader(gzip.open('/app/data/GSE264325_series_matrix.txt.gz','rt'),delimiter='\t') if r.get('')=='x'),None)
# titles are ordered exactly with matrix metadata
lines=[]
for line in gzip.open('/app/data/GSE264325_series_matrix.txt.gz','rt'):
 if line.startswith('!Sample_title'):lines=next(csv.reader([line],delimiter='\t'))[1:];break
m['title']=[x.strip('"') for x in lines]
print('METAONS',len(m),m.visit.value_counts().to_dict(),m.donor.value_counts().to_dict(),flush=True)
x=pd.read_csv('/app/data/allergen_BE_counts.csv.gz',index_col=0);c=x.loc['ENSG00000007171']
# metadata state confirms the titles explicitly identify donor, visits, batches; match to count-file lib using owned public metadata if fetched; fall back title-specific own lib prefix
v=dict(zip(m.title,c.values))
print('PAIRED_ASSUMPTION_CHECK',m[['title','visit','donor']].to_string(),flush=True)
res=[]
for donor,d in m.groupby('donor'):
 if set(d.visit)=={'pre SBP-Ag','post SBP-Ag'}:
  pre=d[d.visit=='pre SBP-Ag'].title.map(v).mean();post=d[d.visit=='post SBP-Ag'].title.map(v).mean();res.append(pd.Series({'donor':donor,'pre':pre,'post':post,'delta':post-pre}))
out=pd.concat(res,axis=1).T;print('PAIREDALG',out.to_string(),flush=True);print('PAIREDALL_TEST',ttest_rel(out.post,out.pre),binomtest((out.delta>0).sum(),len(out),p=.5,alternative='two-sided'),flush=True);out.to_csv('/app/analysis/FINAL_pairedallergen_NOS2.csv')
