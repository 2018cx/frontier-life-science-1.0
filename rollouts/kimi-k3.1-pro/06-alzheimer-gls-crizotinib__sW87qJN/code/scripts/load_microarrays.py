import gzip,csv,pandas as pd,numpy as np,io
def parse_header(line):return next(csv.reader([line],delimiter='\t',quotechar='"'))[1:]
def read_matrix(path):
 vals={};chars=[]
 with gzip.open(path,'rt') as f:
  for l in f:
   if l.startswith('!Sample_title'):vals['title']=parse_header(l)
   elif l.startswith('!Sample_geo_accession'):vals['accession']=parse_header(l)
   elif l.startswith('!Sample_characteristics_ch1'):chars.append(parse_header(l))
   elif l.startswith('!series_matrix_table_begin'):break
  clean=iter(line for line in f if not line.startswith('!'))
  h=next(csv.reader([next(clean)],delimiter='\t',quotechar='"'))
  e=pd.read_csv(io.StringIO(''.join(clean)),sep='\t',names=h,header=None,quotechar='"',na_values=['null','NA'])
 e=e.set_index('ID_REF').apply(pd.to_numeric,errors='coerce');e.columns=vals['accession']
 m=pd.DataFrame({k:vals[k] for k in vals})
 m.index=vals['accession']
 for row in chars:
  for j,x in enumerate(row):
   if ': ' in x:
    k,v=x.split(': ',1);m.loc[m.index[j],k]=v
 return e,m
