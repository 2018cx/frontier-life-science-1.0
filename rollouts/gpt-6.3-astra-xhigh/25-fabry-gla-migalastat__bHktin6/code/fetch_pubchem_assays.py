"""Fetch only NCGC raw assay descriptions used in this analysis; do not use imported activity summaries."""
from pathlib import Path
import json,time,requests
root=Path('/app/analysis/raw')
aids=[1467,2100,2101,2107,2108,2109,2112,2113,2115]
s=requests.Session();out=[]
for aid in aids:
 r=s.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/description/JSON',timeout=60)
 r.raise_for_status();out.extend(r.json().get('PC_AssayContainer',[]));time.sleep(.3)
(root/'migalastat_NCGC_assay_descriptions.json').write_text(json.dumps(out,indent=2))
print('NCGC assay descriptions',len(out),'AIDs',aids)
