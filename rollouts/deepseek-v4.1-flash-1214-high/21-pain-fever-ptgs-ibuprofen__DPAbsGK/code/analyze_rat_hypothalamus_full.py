import numpy as np,re
from scipy import stats
lines=open('/app/analysis/geo199/GSE199231_series_matrix2.txt').read().splitlines(); titles=[v.strip('"') for v in next(l for l in lines if l.startswith('!Sample_title')).split('\t')[1:]]
rows=[]
for i,t in enumerate(titles):
 s=open(f'/app/analysis/rat_gsm/GSM{5967180+i}.txt').read(); inj=re.search(r'injection: (.+)',s).group(1); proc=re.search(r'procedure: (.+)',s).group(1); rows.append((i,inj,proc))
start=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')); mat={}
for l in lines[start+1:]:
 if l.startswith('!series_matrix_table_end'): break
 z=l.split('\t');
 if z[0] in ('17761738','17680795'): mat[z[0]]=np.array([float(x) for x in z[1:]])
for name,pid in [('Ptgs1','17761738'),('Ptgs2','17680795')]:
 y=np.log2(mat[pid]); print('\n',name,'n=',len(y))
 for proc in ['NaCl_injection','celecoxib_injection','SC-560_injection','indometacin_injection','vagotomy','sham_operation']:
  a=y[[i for i,j,p in rows if j=='LPS' and p==proc]]; b=y[[i for i,j,p in rows if j=='NaCl' and p==proc]]
  print(proc,'LPS vs NaCl:',len(a),len(b),'mean diff',round(a.mean()-b.mean(),3),'p',stats.ttest_ind(a,b,equal_var=False).pvalue)
 print('LPS drug vs NaCl+LPS:')
 a=y[[i for i,j,p in rows if j=='LPS' and p=='NaCl_injection']]
 for proc in ['celecoxib_injection','SC-560_injection','indometacin_injection']:
  b=y[[i for i,j,p in rows if j=='LPS' and p==proc]]
  print(proc,len(b),len(a),'diff',round(b.mean()-a.mean(),3),'p',stats.ttest_ind(b,a,equal_var=False).pvalue)
