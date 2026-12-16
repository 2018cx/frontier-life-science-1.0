import json,glob,pandas as pd,os
rows=[]
for f in sorted(glob.glob('/app/analysis/aid*_JSON.json')):
 try: j=json.load(open(f))
 except: continue
 aid=int(os.path.basename(f).split('_')[0].replace('aid',''))
 a=j.get('PC_AssaySubmit',{}).get('assay',{}).get('descr',{})
 name=a.get('name'); src=a.get('aid_source',{}).get('db',{}).get('name'); sid=a.get('aid_source',{}).get('source_id',{}).get('str')
 target=';'.join(x.get('name','') for x in a.get('target',[]))
 for d in j.get('PC_AssaySubmit',{}).get('data',[]):
  vals={x['tid']:x.get('value',{}) for x in d.get('data',[])}
  # map tid names
  tids={x['tid']:x.get('name') for x in a.get('results',[])}
  rows.append(dict(aid=aid,assay_name=name,source=src,source_id=sid,target=target,sid=d.get('sid'),outcome=d.get('outcome'),values=json.dumps({tids.get(k,k):v for k,v in vals.items()})))
df=pd.DataFrame(rows)
# keep BUB1 target records
sub=df[df.target.str.contains('BUB1',case=False,na=False) | df.assay_name.str.contains('BUB1',case=False,na=False)]
sub.to_csv('/app/analysis/pubchem_bub1_assays.csv',index=False)
print(sub.to_string(index=False))
