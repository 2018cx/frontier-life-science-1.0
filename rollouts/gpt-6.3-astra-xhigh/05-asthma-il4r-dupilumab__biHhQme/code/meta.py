import gzip,glob,csv,sys,collections
from pathlib import Path
base=Path('/app/data/raw')
def get(n):
 d=[]
 with gzip.open(base/(n+'.gz'),'rt') as h:
  for s in h:
   if s.startswith('!series_matrix_table_begin'):break
   if s.startswith('!Sample_'):
    k,*a=next(csv.reader([s],delimiter='\t'));d.append((k[8:],a))
 return d
if __name__=='__main__':
 for n in sys.argv[1:]:
  print(n)
  for k,a in get('GSE'+n):
   if k in ['title','characteristics_ch1','source_name_ch1','description','data_processing','supplementary_file_1','treatment_protocol_ch1']:
    print(k,len(a),len(set(a)),[(t[:170],x) for t,x in collections.Counter(a).most_common(10 if k not in ['treatment_protocol_ch1','data_processing'] else 1)])
