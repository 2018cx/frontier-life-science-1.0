import json
import pandas as pd
from scipy.special import ndtri
from numpy import exp
r=pd.read_csv('data/raw/gtex_v8_median.gct.gz',skiprows=2,sep='\t').set_index('Description')
genes='CACNA1C CACNA1D CACNA1S CACNA1F ACTA2 MYH11 TNNT2'.split()
print('GTEx tissue count',len(r.columns)-1)
q=r.loc[genes].drop(columns='Name').T.apply(pd.to_numeric); q.to_csv('analysis/tables/gtex_selected.tsv',sep='\t')
print(q.loc[[t for t in q.index if any(t.startswith(x) for x in ('Artery','Heart','Muscle','Whole Blood'))]].to_string())
for t in q.index[q.index.str.startswith('Artery')]:print(t, 'artery/LV',q.loc[t,'CACNA1C']/q.loc['Heart - Left Ventricle','CACNA1C'])
print('CACNA1C top tissues:',q.CACNA1C.nlargest(8).to_dict())
a=json.load(open('data/raw/refseq_locus.json'))['ncbiRefSeq']; a=[x for x in a if x['name2']=='CACNA1C']; start=min(x['txStart'] for x in a)+1;end=max(x['txEnd'] for x in a)
d=pd.read_csv('data/raw/fg_htn_cacna1c.tsv',sep='\t').dropna(subset=['pval','beta','sebeta','af_alt']); print('gene',start,end)
for b in (0,100_000,500_000):
 for f in (0,0.01):
  x=d[d.pos.between(start-b,end+b) & d.af_alt.between(f,1-f)].sort_values('pval').copy(); best=x.iloc[0]; z=ndtri(.975)
  print(dict(buffer=b,maf=f,n=len(x),n_p5e8=sum(x.pval<5e-8),n_p001=sum(x.pval<.001),top=best.to_dict(),OR=exp(best.beta),CI=exp([best.beta-z*best.sebeta,best.beta+z*best.sebeta]),bonferroni=min(1,len(x)*best.pval)))
  if b==500_000 and f==.01:
   x.head(100).to_csv('analysis/tables/fg_top_common.tsv',sep='\t',index=False)
print('Sensitivity: comparison loci using the same MAF filter and ±500 kb about UCSC transcript bounds')
for gene,lo,hi in [('npr3',32711321,32791720),('umod',20333051,20352715),('cacna1d',53494611,53813733)]:
 x=pd.read_csv(f'data/raw/fg_htn_{gene}.tsv',sep='\t').dropna(subset=['pval','beta','sebeta','af_alt']); x=x[x.pos.between(lo-500_000,hi+500_000)&x.af_alt.between(.01,.99)];s=x.loc[x.pval.idxmin()];print(gene,len(x),sum(x.pval<5e-8),s[['rsids','pos','pval','beta','sebeta','nearest_genes']].to_dict())
