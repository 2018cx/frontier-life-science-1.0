from pathlib import Path
import os,hashlib,sys,pandas as pd,gzip
os.chdir(Path(__file__).resolve().parent)
models=set(pd.read_csv('raw/Model.csv').query('OncotreePrimaryDisease=="Invasive Breast Carcinoma"').ModelID)
for matrix in ['D2_effect','OmicsExpressionProteinCodingGenesTPMLogp1']:
 src=Path('raw/'+matrix+'.csv');sub=Path('raw/'+matrix+'_breast.csv')
 if not src.exists():continue
 with src.open('rb') as f,sub.open('wb') as out:
  out.write(next(f));k=0
  for l in f:
   if l.split(b',',1)[0].decode() in models:out.write(l);k+=1
 print(matrix,k,hashlib.file_digest(sub.open('rb'),'sha256').hexdigest())
if Path('raw/GPL14951.soft.gz').exists():
 with gzip.open('raw/GPL14951.soft.gz','rb') as f, gzip.open('raw/GPL14951.table.gz','wb') as out:
  for l in f:
   out.write(l)
   if l.startswith(b'!platform_table_end'):break
