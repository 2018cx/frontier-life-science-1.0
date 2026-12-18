#!/usr/bin/env python3
#!/usr/bin/env python3
from pathlib import Path
import gzip,csv,hashlib,json,sys
root=Path('/app')
p=root/'data/raw/clinvar/variant_summary.txt.gz'
n=0
with gzip.open(p,'rt',encoding='utf-8') as f:
 reader=csv.DictReader(f,delimiter='\t')
 print('HEADER',reader.fieldnames)
 for row in reader:
  if row['GeneSymbol']=='PKLR':
   print(json.dumps(row,ensure_ascii=False));n+=1
print('PKLR exact GeneSymbol rows',n)
