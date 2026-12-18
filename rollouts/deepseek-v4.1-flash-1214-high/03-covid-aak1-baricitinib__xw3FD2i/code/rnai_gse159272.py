import tarfile,gzip,io,pandas as pd,numpy as np
t=tarfile.open('/app/analysis/raw/GSE159272_RAW.tar')
tables={}
for m in t.getmembers():
 b=gzip.decompress(t.extractfile(m).read()).decode()
 rows=[]
 for l in b.splitlines():
  p=l.split('\t')
  # col3 gene? wait print header columns no header. infer from earlier: chr start end len seq ensembl symbol strand probe...; count maybe col9? Let's inspect all cols
  if len(p)>=10: rows.append(p)
 df=pd.DataFrame(rows)
 tables[m.name]=df
print('example row',next(iter(tables.values())).iloc[0].to_dict())
# count col likely 9 (0-index) = coverage count from earlier line: ['chr1','168132','168159','27',seq,'ENSG...','RP...','-','chr1_...','173','27','27','1.000']
# build per gene aggregate shRNA probes counts for AAK1
for n,d in tables.items():
 sub=d[d[6]=='AAK1']
 print('\n',n,len(sub)); print(sub.to_string(index=False,max_rows=10))
