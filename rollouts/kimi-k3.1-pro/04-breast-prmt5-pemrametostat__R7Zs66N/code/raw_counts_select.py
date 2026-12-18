import requests,io,csv,pathlib,pandas as pd,json,os,time
out=pathlib.Path('/app/analysis')
rows=[]
with open(out/'depmap24q2/AvanaRawReadcounts.csv', buffering=2**22) as f:
 header=next(f).rstrip('\n').split(',')
 print('HEADER_DIM',len(header),'first',header[:15],'last',header[-8:])
 (out/'avana_raw_count_header.json').write_text(json.dumps(header))
 for line in f:
  if line.startswith(('PRMT5 (10419),','PRMT5,','PRMT1 (3276),','PRMT6 (55170),','RPL23A (6147),','EIF3B (8662),','MEP50 (79084),','WEE1 (7465),')):
   fields=next(csv.reader([line]))
   if len(fields)!=len(header):continue
   rows.append(pd.Series(fields[1:],index=header[1:],name=fields[0]))
   print('FOUND',fields[0],len(fields))
   print(fields[:15])
   if 'RPL23A (6147)' in fields[0]: break
if not rows:
 lines=open(out/'depmap24q2/AvanaRawReadcounts.csv').readlines()
 print('NOGENE first data',lines[1][:600]);rows=[]
for i,l in enumerate(lines):
 if 'PRMT5' in l[:120]:print('LINE',i,l[:600])
if rows:
 d=pd.DataFrame(rows);d=d.loc[:,~d.columns.duplicated()].apply(pd.to_numeric,errors='coerce')
 d.to_pickle(out/'avana_prmt_counts.pkl')
 print('COUNTS',d.shape,'nonzero',np.count_nonzero(d.to_numpy()) if False else 'NA')
 print(d.to_string())
 print('DESCRIPTION',d.describe().to_string())
