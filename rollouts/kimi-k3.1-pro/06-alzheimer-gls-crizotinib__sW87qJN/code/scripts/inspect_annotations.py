import gzip,csv
for p in ['GPL570','GPL1930','GPL10558']:
 print('\n',p)
 with gzip.open('/app/data/'+p+'.annot.gz','rt') as f:
  for l in f:
   if l.startswith('ID\t'):
    c=l.rstrip('\n').split('\t');print('columns',c);idx=c.index('Gene symbol')
    for row in csv.reader(f,delimiter='\t'):
     sym=row[idx] if len(row)>idx else ''
     if any(g in sym.split('///') for g in ['GLS','GFAP','AQP4','SLC1A2','GLUL','GRIA1','GRIN1']):
      print({k:row[i] for i,k in enumerate(c) if k in ['ID','Gene title','Gene symbol','GenBank Accession'] and i<len(row)})
    break
