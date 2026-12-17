from fetch import *
import json
ids=['8270344','17463717','8270343'];fetch({'ah'+n+'.json':'https://zenodo.org/api/records/'+n for n in ids});d={}
for n in ids:
 p=raw/('ah'+n+'.json');
 if not p.exists():continue
 j=json.load(open(p));print(n,j['id'],[(f['key'],f['size']) for f in j['files']][:8]);
 for f in j['files']:
  if f['size']<5000000 and f['key'].lower().endswith(('.xls','.xlsx','.csv','.sav','.dta','.txt','.ods','.tsv','.zip')):d[n+'_'+f['key']]=f['links']['self']
fetch(d)
