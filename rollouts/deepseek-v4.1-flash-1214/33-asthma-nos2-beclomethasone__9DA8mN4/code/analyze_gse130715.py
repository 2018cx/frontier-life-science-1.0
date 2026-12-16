import gzip,numpy as np,pandas as pd,json,re
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/analysis/data/GSE130715_tpm.txt.gz'
with gzip.open(p,'rt',errors='replace') as f:
 header=f.readline().rstrip('\n').split('\t'); xrow=None
 for l in f:
  v=l.rstrip('\n').split('\t')
  if v[0]=='4843':xrow=v;break
print('header cols',len(header),'vals',len(xrow)-1);print('header0',header[:4])
meta=json.load(open('/app/analysis/data/GSE130715_sample_meta.json'))
# map column index i to GSM3752371+i; header strips '4R117-P...'
colbase=[]
for h in header:
 m=re.search(r'(4R117-P\d+)-',h);colbase.append(m.group(1) if m else None)
meta_by_code={}
for m in meta:
 code=re.search(r'(4R117-P\d+)-',m['title']).group(1);meta_by_code[code]=m
cols=[c for c in header if c and '_' not in c] # wait header col names already without suffix shown stripped? actual read shows 4R117-P01-...; use
print('column sample count',len(header))
# actual header is tab separated first blank, entries include code
# row values align with header[1:]? first element row[0]=id, row[1:] = header entries (header[0] blank)
codes=[]
for h in header[1:]:
 m=re.search(r'(4R117-P\d+)-',h);codes.append(m.group(1) if m else h)
print(codes[:5],len(codes))
x=np.array([float(v) for v in xrow[1:]]);print('x',x[:10],x.min(),x.max(),'nan',np.isnan(x).sum())
conds=[];patients=[]
for c in codes:conds.append(meta_by_code[c]['treatment condition']);patients.append(meta_by_code[c]['subject id'])
print(pd.Series(conds).value_counts());print(pd.crosstab(patients,conds))
for cond in sorted(set(conds)):
 m=np.array(conds)==cond;print(cond,'n',m.sum(),'mean',x[m].mean(),'sd',x[m].std(ddof=1),'median',np.median(x[m]))
# paired bud vs control each patient; Gs bud vs Gs ctrl
for post,base in [('Control budesonide treated','Control'),('GNAS-knockdown budesonide treated','GNAS-knockdown')]:
 pv=[];bv=[]
 for pt in sorted(set(patients)):
  a=np.where((np.array(patients)==pt)&(np.array(conds)==post))[0];b=np.where((np.array(patients)==pt)&(np.array(conds)==base))[0]
  if len(a)==1 and len(b)==1:pv.append(x[a][0]);bv.append(x[b][0])
 print('PAIR',post,'vs',base,'n',len(pv),'delta',np.mean(np.array(pv)-np.array(bv)),'t',stats.ttest_rel(pv,bv))
# global paired bud vs control on TPM? compute tpm global later
