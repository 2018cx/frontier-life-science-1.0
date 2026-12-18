import gzip,re,csv
p='/app/analysis/data/GSE161245/matrix.txt.gz'
lines=gzip.open(p,'rt').read().splitlines()
fields={}
for ln in lines:
 if ln.startswith('!Sample_') and '\t' in ln:
  k,*v=ln.split('\t'); fields[k]=[x.strip('"') for x in v]
n=len(fields['!Sample_geo_accession'])
rows=[]
for i in range(n):
 d={k[8:]:v[i] for k,v in fields.items() if k in ['!Sample_geo_accession','!Sample_title','!Sample_source_name_ch1','!Sample_characteristics_ch1','!Sample_relation']}
 rows.append(d)
print('n',n)
from collections import Counter
for k,v in fields.items():
 if k=='!Sample_characteristics_ch1':
  print(k,Counter(v))
with open('/app/analysis/data/GSE161245/samples.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=sorted(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
