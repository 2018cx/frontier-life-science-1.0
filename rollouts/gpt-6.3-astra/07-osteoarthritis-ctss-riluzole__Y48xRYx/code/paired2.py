from bulk import *
with gzip.open('gpl15.gz','wt') as h:
 h.write('ID\tplaceholder\tGene symbol\n')
 for l in open('gpl15.txt',errors='replace'):
  a=l.split('\t');
  if len(a)>16 and a[16] in genes:h.write(a[0]+'\t-\t'+a[16]+'\n')
paired(129147,'gpl15.gz')
for i in [57218,129147]:
 d=pd.read_csv(str(i)+'diff.csv',index_col=0);print(i,[(k,round(d[k].mean(),3),round(wilcoxon(d[k]).pvalue,5)) for k in ['cat','MMP13','ADAMTS4','COL2A1']]);print('immune',spearmanr(d.CTSS,d.immune))
