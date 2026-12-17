import requests,json
from pathlib import Path
for n in ['NCT00409175','NCT01994889','NCT00630864']:
 d=requests.get(f'https://clinicaltrials.gov/api/v2/studies/{n}',timeout=60).json(); Path(f'/app/analysis/{n}.json').write_text(json.dumps(d,indent=2))
 print('\n',n,d['protocolSection']['identificationModule'].get('briefTitle'))
 om=d.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])
 for o in om:
  t=o['title'].lower()
  if any(w in t for w in ['stabil','tetramer','hierarchical','mortality','hospital']):
   print('\nTITLE:',o['title']); print('TIME:',o.get('timeFrame'));print('DESC:',o.get('description'));print('DENOMS:',o.get('denoms'));print('CLASSES:',o.get('classes'))
