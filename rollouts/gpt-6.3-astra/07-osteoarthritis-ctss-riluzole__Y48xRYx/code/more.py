from fetch import *
import re,gzip
d={}
for i in [169454,152805,220243]:
 for l in gzip.open(str(i)+'mat.gz','rt'):
  if l.startswith('!Sample_supplementary_file_'):
   for u in re.findall('ftp://([^"]+)',l):
    if ('matrix.' in u or 'genes.' in u or 'features.' in u) and '_raw_' not in u and (i!=220243 or 'Cart' in u):d[u.split('/')[-1]]='https://'+u
for i in [114007,104782,57218,169454,152805]:
 for f in re.findall('href="(GSE[^" ]+)"',open(str(i)).read()):
  if f.endswith('xlsx') or (i==114007 and '_OA_' in f) or (i==152805):
   d['alt'+f]=f'https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE{i}&format=file&file='+f.replace('_','%5F').replace('.','%2E')
   d[f]=geo(i)+f
 d[str(i)+'idx']=geo(i,'matrix/')
batch(d)
