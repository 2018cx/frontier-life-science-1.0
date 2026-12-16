import math,json
from scipy.stats import norm
# raw arterial eQTL with beta/se (GRCh38 positions) vs LDL GWAS exact rsid
eq=[]
with open('/app/data/raw/gtex_artery_coronary_acly.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:eq.append(dict(zip(h,l.rstrip().split('\t'))))
g={}
with open('/app/data/raw/gwas/GCST90018961_acly_region.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')));g[d['rsid']]=d
rows=[]; signs=[]
for x in eq:
 rs=x['rsid']
 if rs not in g:continue
 d=g[rs]
 if x['ref']==d['other_allele'] and x['alt']==d['effect_allele']: s=1
 elif x['ref']==d['effect_allele'] and x['alt']==d['other_allele']: s=-1
 else: continue
 bx=float(x['beta']); sex=float(x['se']); by=float(d['beta'])*s; sey=float(d['standard_error']); py=float(d['p_value']); pe=float(x['pvalue'])
 rows.append((rs,x['position'],bx,sex,by,sey,pe,py))
 signs.append(1 if bx*by>0 else -1)
print('overlapping harmonized variants',len(rows),'negative signs',sum(q<0 for q in signs),'positive signs',sum(q>0 for q in signs))
for r in sorted(rows,key=lambda z:z[6])[:10]: print(r)
# IVW using delta method; not independent but illustrate
num=den=0; ws=[]
for rs,p,bx,sex,by,sey,pe,py in rows:
 w=1/(sey**2/bx**2+(by**2*sex**2/bx**4)); ws.append(w);num+=w*bx*by;den+=w*bx*bx
print('naive all-variant IVW beta_LDL/per unit',num/den,'se',math.sqrt(1/den),'z',(num/den)/math.sqrt(1/den),'p',2*norm.sf(abs((num/den)/math.sqrt(1/den))))
