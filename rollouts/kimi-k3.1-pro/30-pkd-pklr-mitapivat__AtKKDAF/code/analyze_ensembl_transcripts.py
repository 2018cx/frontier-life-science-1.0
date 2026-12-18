import json
from pathlib import Path
import requests,time
root=Path('/app')
full=json.loads((root/'data/raw/ensembl/canonical_transcript_detail.json').read_text())
for t in full.get('Translation',[]) if isinstance(full.get('Translation'),list) else [full.get('Translation')]:print(t)
for tid in ['ENST00000342741','ENST00000392414']:
 r=requests.get(f'https://rest.ensembl.org/sequence/id/{tid}',params={'type':'protein','content-type':'application/json'},timeout=90)
 (root/f'data/raw/ensembl/{tid}_protein.json').write_bytes(r.content)
 try:j=r.json();print(tid,j.get('seq','')[:50],len(j.get('seq','')))
 except:print(tid,r.status_code,r.text[:100])
