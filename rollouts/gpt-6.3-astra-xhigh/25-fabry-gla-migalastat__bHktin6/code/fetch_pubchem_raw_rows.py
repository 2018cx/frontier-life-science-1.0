from pathlib import Path
import requests,csv,io,json
root=Path('/app/analysis/raw'); out=Path('/app/analysis/results')
ids=[1467,2100,2101,2107,2108,2109,2112,2113,2115]
summary=[]
for aid in ids:
 url=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/CSV'
 r=requests.get(url,params={'cid':176077},timeout=90)
 print('AID',aid,r.status_code,len(r.content),r.headers.get('content-type'))
 if r.status_code!=200:continue
 p=root/f'pubchem_AID{aid}_CID176077.csv';p.write_bytes(r.content)
 rows=list(csv.DictReader(io.StringIO(r.text)))
 for row in rows:
  if row.get('PUBCHEM_CID')=='176077':
   summary.append({'AID':aid,'CID':176077,**row})
(root/'pubchem_migalastat_selected_raw_rows.json').write_text(json.dumps(summary,indent=2))
for r in summary:
 print('\nAID',r['AID'],'Outcome',r.get('PUBCHEM_ACTIVITY_OUTCOME'),'score',r.get('PUBCHEM_ACTIVITY_SCORE'),'potency',r.get('Potency'),'efficacy',r.get('Efficacy'),'curve',r.get('Curve_Description'),'max',r.get('Max_Response'),'QC',r.get('Compound QC'))
 print('activity_fields',{k:v for k,v in r.items() if k.startswith('Activity at ')})
