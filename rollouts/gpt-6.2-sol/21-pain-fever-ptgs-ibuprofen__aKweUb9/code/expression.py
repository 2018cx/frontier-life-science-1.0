import csv, gzip, re
from pathlib import Path
import numpy as np
from scipy.stats import ttest_ind,ttest_1samp
R=Path('/app/data/raw')
mouse=['Ptgs1','Ptgs2','Ptges','Ptger3','Il1b','Actb','Gapdh']
def parse(f):return csv.reader(gzip.open(R/f,'rt',encoding='utf-8',errors='replace'),delimiter='\t')
r=parse('GPL1261.annot.gz'); probes={x[0]:x[2] for x in r if len(x)>3 and x[2] in mouse}; r=parse('GSE3253.txt.gz');
for row in r:
 if not row:continue
 if row[0]=='!Sample_title': labels=row[1:]; print('GSE3253 samples',labels)
 if row[0] not in probes:continue
 v=np.array(row[1:],dtype=float);v=np.log2(np.maximum(v,1));
 print(probes[row[0]],row[0],end=' ')
 for age in ['Adult','Aged']:
  a=v[[f'{age}_LPS' in l for l in labels]];b=v[[f'{age}_Saline' in l for l in labels]]; print(age,len(a),len(b),round(a.mean()-b.mean(),3),round(float(ttest_ind(a,b,equal_var=False).pvalue),4),end='; ')
 print()
# Normalize gene counts by library-size via DESeq median-of-ratios on genes with positive counts across all samples.
r=parse('GSE120596-counts.txt.gz'); h=next(r); data=list(r); arr=np.array([x[2:] for x in data],dtype=float); assert np.isfinite(arr).all() and (arr>=0).all()
r=parse('GSE120596-meta.txt.gz'); meta={}
for x in r:
 if not x:continue
 if x[0]=='!Sample_title': titles=x[1:]
 if x[0]=='!Sample_characteristics_ch1' and x[1].startswith('drug treatment:'): meta=dict(zip([y.replace('_','.',1) for y in titles],[e.split(': ',1)[1] for e in x[1:]]));break
ids=[x.split('.',1)[1] for x in h[2:]]; assert len(ids)==len(set(ids)) and all(x in meta for x in ids); groups=np.array([meta[x] for x in ids]);
keep=np.all(arr>0,axis=1); ar=arr[keep]; factors=np.median(ar/np.exp(np.log(ar).mean(axis=1))[:,None],axis=0);xnorm=np.log2(arr/factors+0.5);
base={x.split('.')[0]:i for i,x in enumerate(ids) if x.endswith('baseline')};post={x.split('.')[0]:i for i,x in enumerate(ids) if x.endswith('post-surgery_1')};
print('GSE120596',len(ids),'libraries, genes for size factors',sum(keep),'paired subjects by arm',{a:sum(groups[j]==a for k,j in post.items() if k in base) for a in sorted(set(groups))});
for gene in ['PTGS1','PTGS2','PTGES','IL1B','ACTB','GAPDH']:
 i=[i for i,x in enumerate(data) if x[1]==gene]; assert len(i)==1; i=i[0]; d={a:np.array([xnorm[i,j]-xnorm[i,base[k]] for k,j in post.items() if k in base and groups[j]==a]) for a in sorted(set(groups))}; print(gene,[(a,round(v.mean(),3),round(float(ttest_1samp(v,0).pvalue),4)) for a,v in d.items()], 'ibuprofen-placebo',round(d['ibuprofen sodium'].mean()-d['Placebo'].mean(),3),round(float(ttest_ind(d['ibuprofen sodium'],d['Placebo'],equal_var=False).pvalue),4))
