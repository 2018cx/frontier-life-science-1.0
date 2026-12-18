import json,re,pandas as pd,io
for cid in [21700,62965,20469]:
 x=json.load(open(f'/app/analysis/pubchem_{cid}_assays.json'))
 rows=x['Table']['Row'] if 'Row' in x['Table'] else []
 exact=[]
 for r in rows:
  d=dict(zip(x['Table']['Columns']['Column'],r['Cell']))
  s=' '.join(str(v) for v in d.values())
  if re.search(r'(?i)(NOS2|iNOS|inducible nitric|nitric.oxide.synthase|nitric oxide synthase)',s):
   exact.append(d)
 print('\nCID',cid,'total assay rows',len(rows),'NOS-related',len(exact))
 for d in exact[:30]:print({k:d.get(k) for k in ['AID','Activity Outcome','Target GeneID','Target Accession','Activity Value [uM]','Activity Name','Assay Name','Assay Type']})
 pd.DataFrame(exact).to_csv(f'/app/analysis/pubchem_{cid}_nos_related.tsv',sep='\t',index=False)
