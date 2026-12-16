from data import *
d={}
for i in ['211726','147333','261706','197289','58663']:
 for a in B(open(i),'html.parser').select('a'):
  f=a.get('href','');
  if re.search('snRNA-seq_human|DEG|RPKM|261706_RAW|filelist',f):d[i+f]=path(i)+'suppl/'+f
 d[i+'meta']=path(i)+'matrix/GSE'+i+'_series_matrix.txt.gz'
 if i in ('211726','147333'):d[i+'counts.gz']='https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=GSE'+i+'_raw_counts_GRCh38.p13_NCBI.tsv.gz&acc=GSE'+i
with c.ThreadPoolExecutor(10) as p:
 for x in p.map(lambda k:len(get((k,d[k]))),d):print(x,flush=True)
